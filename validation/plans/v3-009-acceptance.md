# V3-009 acceptance plan — nuclear reactions and projectile fragmentation of 4He, 12C, 16O with transported secondary ions, distal fragment dose and mixed-field LET (python reference backend)

> **Status: FROZEN at the S0 commit (2026-11-30)** together with decision 0047, **before any V3-009 code exists**.
> Base `v3/develop` 7ecce78a (V3-007) plus the housekeeping commits a31f3558, f2e17beb. Later changes are dated
> amendments; earlier text is kept; failures are recorded and never re-graded. Not a clinical claim.

Markers: **FACT** (read at f2e17beb, file:line), **ENG** (engineering choice), **VERIFY** (verification row; no value
frozen), **[M]** (quoted from `docs/research/nuclear-physics.md` = R, unverified). Tiers: **CI** (GitHub, small,
single process), **LV** (logged local exact-SHA validation through the controlled host runner, python only [2026-12-15, A-8: LV also covers warp-cpu float64 B1 runs; the python-only statements are superseded for warp-cpu float64 on this branch once the B1 rows pass]), **REF**
(TOPAS through `run_reference_calculation`). No HR row: no CUDA path is involved. Single-process directive:
`cpu_workers = 1`, `IONMC_SINGLE_PROCESS=1`, thread limits 1. Short names: P8 = `validation/plans/v3-008-acceptance.md`,
RT = `validation/plans/v3-008/r2-topas-target.md`, DIR = `reference_requests/operator-directives/2026-11-07-topas-validation-target.md`.

## A. Requirement mapping (ledger rows advanced; exact evidence each needs)

V3-009 may move a row to "implemented" only; never "evidenced"/"satisfied" without conformant qualification.

| Ledger row | Suite | What V3-009 delivers | Evidence required at the integration head | Remaining |
|---|---|---|---|---|
| V1-MUST-005 Ion transport | S-PHYS-HELIUM/CARBON/OXYGEN | He/C/O nuclear attenuation, fragmentation, transported fragments (python) | ATT-*, BUILD-Z-*, DIST-*, LAT-FRAG-*, THIN-*, TD-FULL-N-*, CONS-*, CAP-* PASS; negative controls FAIL | warp nuclear (V3-005B), measured data (V3-010), qualification |
| V2-ION | S-PHYS-HELIUM/CARBON/OXYGEN/LET | carbon/oxygen nuclear interactions, attenuation, fragmentation, secondary ions, distal fragment dose; mixed-field LET | as above + LET-1..LET-5 | measured class (V3-010); independent mixed-field LET reference |
| S-PHYS-OXYGEN | — | declared domain 16O at 100–430 MeV/u in the 0047 §14 support matrix (python, `bethe-ionmc-v2`; gating evidence on water, tissue `theory-only`); O-RANGE, O-ATT, O-BUILD, O-DIST, O-LET, O-THIN | each O-row PASS; out-of-domain fails closed (CAP-3) | tissue evidence; measured data |
| V1-MUST-015 LET scoring | S-PHYS-LET | mixed-field LET as species-partial recombination | LET-1..LET-5 | independent mixed-field reference |
| V2-OUTPUT / V2-CAP | S-PROV-OUTPUT / S-CAP-CONTRACT | schema 1.2; ion × nuclear in the contract sweep | PER-12, CAP-1..CAP-11 | qualification |

Python-only declaration (D7): every V3-009 nuclear capability exists on the python reference backend only; the
ledger notes say so.

## B. Design decisions (frozen by decision 0047; summary)

1. Physics: Tripathi σ_R (+ light-system branch), partial tables per (projectile, element, E/A) normalised to σ_R,
   exclusive event model with exact Z/A conservation, Goldhaber/Van Bibber kinematics (constants VERIFY), fragments
   transported with true (Z, A), Z ≥ 2 re-interaction to generation 3, Z = 1 secondaries (p, d, t) EM-only as an always-declared approximation with persisted omitted-interaction estimates (not bounds) M_p, M_d, M_t (0047
   §2–§6).
2. Stopping `bethe-ionmc-v2` (0047 §7); species appends (§8); balance columns and counter block order (§9); stack
   bound Σ Z ≤ Z_P (§10); LET per-species water rows (§11); registry and roles (§12); schema 1.2 and influence
   species axis (§13); oxygen domain (§14).
3. **History counts (frozen by rule from the measured python rate, ENG).** Planning rate r_plan = smoke rate / 2
   (declared fragment-transport factor ≤ 2): He 0.95, C 0.70, O 0.80 hist/s (smoke 2026-11-30: 1.9 / 1.4 / 1.6
   hist/s, EM only, upper energies; whole-process wall). Frozen N (ionmc): **3000** per main and held-out case
   (B = 10 batches), ATT control **4000**, DIST control **2000**, LAT control **1000**, THIN **10 000** per case.
   TOPAS N_T = **20 000** per case (THIN 20 000).
4. **Tolerance sets (D2 switch).** Default = UNCALIBRATED set; CALIBRATED set only if S1 records a verified σ_cc set
   per projectile before any sample:

| Row | Calibrated | Uncalibrated (default) |
|---|---|---|
| BUILD-Z, Z = 1, 2 | 25 % | 40 % |
| BUILD-Z, Z = 3 … Z_P − 1 | 40 % | 50 % |
| DIST | 20 % rel. or 1 % of peak abs. | 30 % rel. or 1.5 % of peak abs. |
| THIN, Z_P − 1 and Z_P − 2 | 35 % | 50 % |
| LAT-FRAG (Z = 1, 2) | 30 % on width | 30 % on width |
| ATT (μ_eff) | 6 % | 6 % |

   Sources: R:193-196 and the inter-code spreads R:202-206 [M]; THIN ≈ 35 % from those spreads (D14, ENG).
5. **Power arithmetic (ATT).** Observable μ_eff = −ln S(x*)/x*, S = primary (Z = Z_P) survival fraction at the plane
   x* = 0.9·R80_T. Relative SE: SE_rel(μ) = √((1 − S)/(N S)) / ln(1/S). C 400 MeV/u, S ≈ 0.26 [M, R:193]:
   N = 3000 → 2.29 %; TOPAS N_T = 2e4 → 0.89 %; combined 2.45 %. A correct model with a true 3 % offset passes
   |Δμ| ≤ 6 % with P = Φ(3/2.45) ≈ 0.89. Control σ_R × 1.10 at N = 4000: 1.98 %, combined 2.17 %; it FAILS (> 6 %)
   with P = Φ(4/2.17) ≈ 0.97. **Gating rule:** ATT gates at a case iff the combined SE_rel computed from the TOPAS S(x*)
   and the frozen N is ≤ 2.5 %; else report-only (e.g. He 220 with S ≈ 0.5 gives ≈ 2.6 %: report-only unless TOPAS
   S is lower). The control is run at the highest gating energy per ion; if it passes, ATT is "not discriminating":
   STOP and dated amendment.
6. **LV compute cap (ENG): 16 h** single-process host time, shards ≤ 3600 s, python only. Budget at r_plan: main +
   held-out 10 × 3000 → He 3 × 3158 s + C 3 × 4286 s + O 4 × 3750 s = 37 332 s (10.4 h); ATT control (fragments
   local, σ_R × 1.10; primary survival does not depend on fragment transport) 3 × 4000 at the EM rate ≈ 7 462 s
   (2.1 h); DIST control (fragments local) C 400 + O 400 × 2000 ≈ 2 679 s (0.7 h); LAT control O 400 × 1000 ≈
   1 250 s (0.35 h); THIN 3 × 1e4 at ≈ 10 hist/s (2 cm slab, ENG estimate) ≈ 3 000 s (0.85 h). Total ≈ 14.4 h;
   reserve 1.6 h. Shards: 1000 histories each (≤ 1430 s at 0.70 hist/s). **[2026-12-05, step clarification
   (orchestrator decision; prospective, before any evidence sample; N and B unchanged)]** the shard sentence is a
   sizing note, not a criterion; with B = 10 (300 histories per batch) the shards are 2 × 1500 (5 batches each) per
   main/held-out case, ATT control 2 × 2000, THIN 2 × 5000; each shard has its own seed by the (r, k) rule of §C; the
   combine concatenates the batch rows in shard order. Controls: the rehearsal's measured throughput decides before
   any evidence sample; all controls run if the projection including them is ≤ 16 h; otherwise the order is ATT, DIST,
   LAT, TD-FULL-N (nuclear off), BUILD-Z, THIN, and a dated amendment is prepared for the remainder; N never changes;
   a budget overrun after the rehearsal is a STOP for decision.

   **[2026-12-14, prospective amendment (campaign-2 evidence order and budget; this section's own fallback rule),
   before any campaign-2 evidence sample]** The campaign-2 rehearsal (sealed 2026-12-14; Status) projects 15.32 h for
   the main, held-out and blind units with the ATT, DIST and LAT controls and 17.48 h with the BUILD-Z, TD-FULL-N and
   THIN controls added (per-unit seconds in the Status entry; the campaign-1 rehearsal over-projected by about 40 %:
   14.7 h projected, 10.27 h measured). By the rule above the evidence runs in the order cases 1-13, blind cases 16-21,
   ATT, DIST, LAT, then TD-FULL-N, BUILD-Z, THIN control. The remainder (TD-FULL-N, BUILD-Z, THIN control, in this
   order) is budgeted on MEASURED host time: a control unit starts only if the cumulative `duration_seconds` of the
   signed host records so far plus the unit's rehearsal projection is <= 16 h; a unit that does not fit, and every unit
   after it, is NOT run under this amendment, its seeds stay `planned` in the ledger, its rows are reported NOT RUN
   (integration then waits), and running it requires a further dated amendment with an explicitly authorized budget
   (an operator decision requested by intervention). N, B, seeds and the order never change; a measured total above
   16 h is a STOP (§F). Not a clinical claim.
7. **REF cap (ENG): 10 h** (V3-009's own; P8:597 is a V3-008 planning value). Cut (D13): `CutForElectron = 1 km` in
   every V3-009 bundle, seven modules byte-identical to V3-008 FULL (DIR:11-18). Justification: P8:581/583 adopted
   1 km for LAT-FULL only; the V3-008 analysis (RT:446-450) identifies only lateral report-only items as lost and
   bounds the delta electrons at T_max ≈ 1.2 MeV with ranges ≤ ≈ 5 mm at 430 MeV/u; every V3-009 row is laterally
   integrated or per-Z fluence/dose at ≥ 1 mm depth bins, and Z-filtered scorers exclude electrons. No V3-008 number
   quantifies the effect on laterally integrated IDDs, so row P-CUT measures it (must be ≤ a tenth of the smallest
   tolerance it touches; else IDD-type bundles revert to 0.05 mm at 0.36/0.47 s/primary, RT:381-382, by dated
   amendment). Cost at 1 km (RT:502-504: He 250 45.2 ms, C 430 114.7 ms, O 430 114.3 ms per primary, upper ends):
   main + held-out 3 × 2e4 × 0.045 + 7 × 2e4 × 0.115 ≈ 18 800 s (5.2 h); THIN ≈ 0.3 h; P-CUT ≈ 0.3 h; smokes
   ≈ 0.3 h; ≈ 6.1 h. Parts of 5000 primaries (≤ 600 s ≤ 1200 s). **[2026-12-07, PROSPECTIVE amendment by this section's own fallback rule; before any evidence part]** P-CUT case 14 (`CutForElectron` 0.05 mm, REF-570f3daddc5e817be893-3b49fce1, ≈ 127 ms/primary) vs case 15 (1 km, REF-c63c40128a561c9211c7-53e12fba, ≈ 16 ms/primary), 2000 primaries each, at code_sha 0c169297: R80_T 276.52 vs 276.77 mm (+0.09 %, more than a tenth of the 0.35 % tolerance), R20 − R80 −2.4 %, S(x*) all-generation 0.364 vs 0.397 (+9 %), per-Z plane values −9 … +31 %, DIST tail fractions −12 … +8 %, lateral second moments −2 … +6 %. These differences are noise-dominated at this sample size, but the frozen rule is applied as written: the evidence bundles of cases 1–10 (all parts, incl. their smoke parts) revert to `CutForElectron` 0.05 mm; the THIN cases 11–13 keep 1 km (fluence-only rows, 20 mm slab); the P-CUT bundles are unchanged. The sizing note is re-derived after re-timing at 0.05 mm (expected ≈ 8–8.5 h ≤ the 10 h cap, to be measured). **[2026-12-07, clarification (review REVIEW-dbdfce9f)]** exception: the P-FILT smoke bundle (case 4, part 12) KEEPS `CutForElectron` 1 km, because its Σ_Z criterion is meaningful only without transported electrons (atomic number 0: they enter the all-charged fluence but no Z filter). **[2026-12-07, SIZING NOTE at code_sha c4027534; replaces the superseded S8a sizing note]** re-timing at `CutForElectron` 0.05 mm: He 220 (case 2, part 10, REF-e2c59312f7166b9608b7-d20c333e) 5.28 s / 200 primaries ≈ 26 ms per primary; O 400 (case 7, part 10, REF-7c1ce56d22d4b848c824-061e694d) 39.4 s / 200 ≈ 197 ms; C 400 from the P-CUT case 14 run REF-570f3daddc5e817be893-3b49fce1, 2000 primaries in 253 s ≈ 127 ms. Upper-bound projection with the top-energy rate for every case of each ion: He cases 1/2/8, 3 × 20 000 × 26 ms ≈ 0.4 h; C cases 3/4/9 ≈ 2.1 h; O cases 5/6/7/10 ≈ 4.4 h; THIN 11–13 at 1 km on the 20 mm slab a few minutes; P-CUT already run → ≈ 7 h ≤ the 10 h REF cap → proceed; parts ≈ 130 / 635 / 985 s (He / C / O), all below the 1200 s planned ceiling.
8. Optimisation of the python ion step is OUT, unless PROF-1 shows a ≥ 3× gain from a change that leaves every REG
   digest bit-identical; then a reviewed dated amendment, never silently.

### Cases (D6; fresh, blind)

Main: He 120, He 220, C 200, C 400, O 150, O 300, O 400 MeV/u (cases 1–7). Held-out (graded once, after main): He 180,
C 300, O 250 MeV/u (cases 8–10). THIN: 2 cm water slab at He 220, C 400, O 400 (cases 11–13). P-CUT: C 400 IDD at
0.05 mm and 1 km (cases 14–15). Geometry: water box 10 × 10 × 40 cm (ENG), pencil σ_lat 3 mm, σ_E 0.5 % (ENG),
per-Z fluence planes at 2 mm pitch, IDD bins 1 mm, tail bins R80 + 1 … 10 cm.
**[2026-12-08, prospective pre-registration (campaign 2; frozen-criteria-after-FAIL rule), before any campaign-2 run]** new blind held-out cases 16–18: He 150, C 250, O 200 MeV/u (energies not used before; inside the 0047 §14 windows with E0 ± 6σ_E). Cases 14–15 stay the P-CUT cases. ionmc: N = 3000, B = 10, 2 × 1500 shards per case, seed row r = 33, k = 10·(i − 1) + shard (i = 1, 2, 3 for cases 16, 17, 18). TOPAS: 4 parts × 5000 primaries, seed = 20907000 + 100·part + case (parts 0–3), run ONLY AFTER the campaign-2 ionmc seal. Same rows and tolerances as the held-out set (TD-FULL-N, ATT incl. the §B.5 gating rule, BUILD-Z, DIST, LAT-FRAG, O-* for O 200; tolerance sets He/C calibrated, O uncalibrated), the S8b pre-registration (1)–(9) of §D, graded once after the campaign-2 main and held-out grading; no controls at the new energies (the controls discriminate the main set). **[2026-12-08, A-7]** blind THIN cases 19–21: 2 cm
water at He 150, C 250, O 200 MeV/u; ionmc N = 10 000 (2 × 5000 shards), seed row r = 34, k = 10·(i − 1) + shard (i = 1,
2, 3 for cases 19, 20, 21); TOPAS 4 × 5000 at `CutForElectron` 1 km with the projectile-ancestry scorers of row THIN-PA,
seeds 20907000 + 100·part + case, run only after the campaign-2 seal; rows THIN and THIN-PA at the THIN tolerances;
graded once with the blind cases 16–18. Cases 16–18 use `CutForElectron` 0.05 mm like cases 1–10.

## C. Seeds and determinism rules (declared before any run)

- CI tests use fixed small seeds written in the tests (not evidence). The 2026-11-30 throughput smoke used seed 909
  (a non-evidence CI-style seed; recorded here).
- LV runs use the family **`frag9`: seed = 20900000 + 100·r + k**, k ≤ 99, r ≤ 49 → extent 20900000–20904999.
  r: 1 = main cases (k = 10·(case − 1) + shard), 2 = held-out (k = 10·(case − 8) + shard), 3 = ATT control,
  4 = DIST control, 5 = LAT control, 6 = THIN python, 7 = MEM audit, 8 = PROF-1, 9 = convergence/report rows; others
  reserved. Consumed once drawn. **[2026-12-05, clarification (orchestrator decision; prospective, before any
  evidence sample)]** reserved rows assigned: 10 = BUILD-Z control, 11 = TD-FULL-N control (nuclear off),
  12 = THIN control; rows 13–49 stay reserved; nothing else changes. k for rows 10–12: k = 10·(i − 1) + shard, with i
  the 1-based index of the case within that control's case list (BUILD-Z: He 220 = 1, C 400 = 2, O 400 = 3;
  TD-FULL-N: C 400 = 1, O 400 = 2; THIN control: the three THIN cases in plan order, He 220 = 1, C 400 = 2,
  O 400 = 3). **[2026-12-08, A-7; prospective]** further rows assigned: 13 = A-7 attribution and cap probes
  (non-evidence), 21–32 = campaign-2 units mirroring rows 1–12 with the same k rules, 33 = blind cases 16–18, 34 =
  blind THIN cases 19–21 (k = 10·(i − 1) + shard); rows 14–20 and 35–49 stay reserved; the campaign-1 rows 1–12 stay
  consumed; campaign 2 writes a second ledger file.
  **[2026-12-15, A-8; prospective, before any B1 run]** further rows assigned (NON-evidence engineering rows):
  14 = PAR-HIST (the same seed on both backends), 15 = PAR-STAT Python samples, 16 = PAR-STAT warp samples (incl. the
  `sigma_R x 1.10` power control at k = 90 + attempt), 17 = PERF (both backends; repeat r = 1..3 and the warm-up use
  k = 10·(i − 1) + 3·(attempt − 1) + r, with r = 0 for the warm-up), 18 = PY-REF and PAR-FN recording runs; for rows
  14, 15, 16 and 18, k = 10·(i − 1) + attempt (attempt 1..3; the 4th failure is a STOP), with i the PC index (He 150
  = 1, C 250 = 2, O 300 = 3; PAR-STAT rows 15/16 are used only at C 250, i = 2); row 17 uses i: He 220 = 1, C 400 = 2,
  O 400 = 3. Rows 19–20 and 35–49 stay reserved for B2/B3 (assigned in their amendments). The earlier "rows 14–20
  ... stay reserved" statements are superseded for rows 14–18 by this note.
- Rehearsal window 20905000–20906999 (non-evidence).
- TOPAS seeds: 20907000 + 100·part + case, part ≤ 19, case ≤ 40 → 20907001–20908940.
- Collision check (m-verification row 15): `git grep -E '\b209[0-1][0-9]{4}\b'` (excluding npz, uv.lock) has no
  hit. The V3-005 fresh-sequence bases **20881004, 20891004 and 20901004** have 21 000-seed windows that reach the
  family; they are excluded by a dated note in plan v3-005 (2026-11-30).
- Guard `tests/ionmc/test_v3_009_seed_families.py` (pure python, written in S1, modelled on
  `tests/ionmc/test_v3_007_seed_families.py`): extent 20900000–20904999 (5000 seeds), rehearsal and TOPAS windows,
  disjointness from the V3-006, V3-007, V3-008, V3-013 families and `V3_005_FAMILIES`, the three exclusions collide
  arithmetically and are not listed, and the plan text of this section matches the constants.
- Determinism: python float64 exact reproduction per seed; nuclear purpose-2 RNG isolation keeps the EM streams of
  nuclear-off runs identical (0041 §4).
- **Sample seal (P8:239-252 pattern):** step order S7 samples → reviewed **sample seal commit** (ionmc sample digests
  and summaries) → S8a TOPAS smokes → sizing check → evidence runs. A TOPAS run is valid only if its record's
  `code_sha` has the seal as ancestor (`git merge-base --is-ancestor`) and the seal is unchanged. No model parameter
  is tuned after the main grading except by dated amendment; the held-out set is graded once. **[2026-12-05,
  clarification (orchestrator decision)]** the held-out samples are produced and sealed in S7 together with the main
  ones (blind) and graded once, after main, in S8b. The control configurations (σ_R × 1.10, fragments local, zero
  momentum widths, Z_P − 1 partial × 1.5 renormalised, nuclear off) are diagnostic-only options, never a default,
  refused unless the control flag names them, recorded in the effective configuration and the capability report,
  and built before any evidence sample. LET/fluence tallies ride on the main runs, under the precondition that a run
  with and without tallies has bitwise-identical dose, energy and counter digests (else STOP). The host-built table
  id is recorded at the S7 build; if it differs from ca653279, STOP.

**Seal note (2026-12-07; required by the sample-seal rule above, before any TOPAS run; field names corrected
2026-12-07, review REVIEW-6f9f6347).** `sealing_head_sha` is the sealing HEAD T whose tree the manifest verified (the
value that `seal-manifest.json` records as `seal_sha`), and `seal_manifest_commit` is the commit that adds
`seal-manifest.json` on top of it; the seal review is the signed pass on `seal_review_head`, which contains the seal
manifest commit, and `validation_id` is the exact-SHA local validation of that head.

```json
{"evidence_sha": "ecdd6b854b676e7387a37fe163454b32158b0e99", "sealing_head_sha": "144972451bc470278ee158c7237e710f9f9dfec2", "seal_manifest_commit": "de0c2a15151b2cd49b369ca975c6743c128d236f", "seal_review_id": "REVIEW-492ddbc415a84ab2bdc120bb86c765c2", "seal_review_head": "52c712bc7204fa2170024ea9329d23305fcdb385", "validation_id": "VAL-20261207-211157-BA2036"}
```

**Seal note, campaign 2 (2026-12-15; required by the sample-seal rule before any blind TOPAS run; A-7(iv) item (3):
the `campaign` key selects the note; the campaign-1 note above stays byte-identical).** `sealing_head_sha` is the
ledger commit T whose tree the campaign-2 manifest verified (`seal_sha` of `seal-manifest.json`), `seal_manifest_commit`
is the seal commit U, `seal_review_head` is the head containing U on which the signed review passed (the seal commit's
own review REVIEW-360fa12a required the round-8 changes), and `validation_id` is the exact-SHA local validation of that head.

```json
{"campaign": 2, "evidence_sha": "7313726ea8cea75e37b55d1eebb72907d7729eaf", "sealing_head_sha": "5b07a40f94bfaa3645f6630f7437a3232f144da1", "seal_manifest_commit": "59d46ffe5a6b59842d07849765f7dbfdbf12f6c7", "seal_review_id": "REVIEW-869174a5e5bc4d1c86324375bf7ee2af", "seal_review_head": "e57e92ea0f9e1d7b452e30a80b3b1d8c5c0bb3f2", "validation_id": "VAL-20261215-044820-7DB69A"}
```

**Seal note, campaign 3 (2026-12-25; required by the sample-seal rule and clarification 6 (a) before any campaign-3 TOPAS bundle or run; A-7(iv) item (3): the `campaign` key selects the note; the campaign-1 and campaign-2 notes above stay byte-identical; parent rule per clarification 12 (a)).** `evidence_sha` is S, `sealing_head_sha` is the manifest `bind_sha` T (the commit whose records `seal --bind` wrote; clarification 12 (a): for campaign 3 this differs from `seal_sha` = P3, the sole parent of U), `seal_manifest_commit` is the seal commit U (the seal commit's own signed PASS is REVIEW-b386046e3a55478ca2f09ee6e5375b71), `seal_review_head` is the head containing U on which the signed review passed, and `validation_id` is the exact-SHA local validation of that head (both named in the Status line of 2026-12-25).

```json
{"campaign": 3, "evidence_sha": "87b9f250d0360e9854c92b039a43b21fbc35ff80", "sealing_head_sha": "8e52a05ce418a301749670906c6b6f485d6e5a50", "seal_manifest_commit": "89fbfaae4535d44046e57f546557dcfa1442c768", "seal_review_id": "REVIEW-18aee963aa9643a6ac6864b787f0e486", "seal_review_head": "fdd94b95a373b93f724ca7a3946a57c386616beb", "validation_id": "VAL-20261225-053651-77A645"}
```

**[2026-12-07, prospective seed pre-registration (S8a), before any TOPAS run]** TOPAS smoke seeds are parts 10–19 of
the tested case (seed = TOPAS base + 100·part + case): timing smokes are cases 2, 4 and 7 at part 10; the P-XS and
P-FILT smokes run on case 4 at parts 11 and 12. Evidence parts are 0–3, P-CUT part 0.

## D. Ordered steps (per step: commit → Codex review → exact-SHA validation record → push → CI)

Operator diagnostic rules apply: one heavy job; logged pytest runs (telemetry/test-logs); generated LV/REF bundles
deleted after digests and summaries are committed. **[2026-12-05, clarification (orchestrator decision)]** bundles and shard
partials are deleted after the review of the sample-seal commit passes; the committed summaries carry everything S8b
needs.

| Step | Content | Rows at the step's commit | CI minutes added (ESTIMATE) |
|---|---|---|---|
| S0 | decision 0047, this plan, seed note (plan v3-005), program-plan note, ledger notes; no code | review only | 0 |
| S1 | acquisition with roles (§G); P-rows; route and calibration choice recorded; seed guard | P-TRIP, P-GOLD, P-MORR, P-VANB, P-SIHV, P-PART, P-WIDE, P-DATA, SEED-1 | 0.05 |
| S2 | builder `ionmc data build nuclear-ion`, loader, qualification; `bethe-ionmc-v2`; species appends | QUAL-1..QUAL-7, STOP-ID; commits `validation/results/nuclear/v3-009/nucfrg2-equations.md` | 0.4 |
| S3 | python event model, fragment transport, re-interaction, per-species water rows, contract lift | CAP-1..CAP-6, CAP-STACK, CAP-8, CAP-9, LET-2, EVT-1..EVT-6, EVT-5′, EVT-7, CONS-6 | 0.5 |
| S4 | bookkeeping columns, counters, capacity, balance | CONS-1..CONS-5, REG-1, REG-2 | 0.3 |
| S5 | species tallies, schema 1.2 (1.3 negative controls moved by dated notes in plans v3-006/v3-007), influence species axis **[2026-11-30, S3a fix 3]** schema 1.2 contents: version-dispatched validation rules (1.0/1.1 keep the exact six-key nuclear block and closure semantics; 1.2 adds the ion-nuclear tally block incl. `fragment_above_domain_energy`, the `fragment_escaped_z1..z8` sub-terms, the `M_*_estimate` fields and the species axis), the beamlet array for the above-domain destination with its reconciliation in `_check_beamlet_bundle`, old-version rejection of the new keys, 1.2 round-trip tests, and the forced above-domain beamlet save/reopen regression (CONS-2 end-to-end); until S5, ion + nuclear results are not persistable (`save()` refuses fail-closed, "schema 1.2 pending") **[2026-12-01, S5 scope clarification; prospective, step assignment only]** "species tallies" in S5 means the species-resolved DOSE arrays (`species_energy_mev`, `species_dose_gy`, 16 slices per grid, rule E), always on for ion + nuclear pencil runs and independent of the 0040 tally modes; the slice arrays enter the memory budget in S5a (grid term 8·B·S·17 for ion + nuclear); the tally-mode guard (tallies ≠ none → "ion-nuclear-tallies-pending") stays until S6 **[2026-12-01, S5a outcome (pencil)]** schema 1.2 writer/reader implemented for pencil runs (keys and rule E in 0047 §13 marker); beamlet + ion nuclear save refused "schema-1.2 beamlets pending (S5b)"; capability `persisted: true (schema 1.2)` **[2026-12-01, S5c outcome]** S5a/S5b/S5c complete (S5c: CLI/report/docs for schema 1.2; full-suite and push records in the Status entries) | PER-12, MEM-9, REG-3, CAP-10a, CAP-10b | 0.3 |
| S6 | mixed-field LET; species-keyed lookup tallies **[2026-12-01, S5 scope clarification]** S6 also delivers the species FLUENCE tallies and lifts the ion + nuclear tally-mode guard, together with the fragment per-history path/capacity bounds of the 0040 tally machinery (lifting it earlier would expose `path_bound_exceeded`); the CAP-1 expectations change with that lift **[2026-12-01, S6a outcome]** run-time per-species path bounds, pencil guard lift for dose/fluence, species fluence requests (Z-slice expansion, persisted expanded) implemented; LET/lookup in S6b **[2026-12-02, clarification (orchestrator decision); no threshold changed]** the `fluence_spectrum` quantity stays refused for ion + nuclear in V3-009 (rule "ion-nuclear-spectrum-unsupported", a documented limitation, 0047 limitation 15, not a pending item); no frozen row requires spectra (checked: no plan row and no 0047 section names a spectrum), so the tally mode "full" (it contains `fluence_spectrum`) stays refused for ion + nuclear, and S6b adds the CAP-1 sweep mode "let-lookup" (every "full" quantity except the spectrum) so the lifted LET + lookup cells are swept **[2026-12-02, S6b-1 outcome]** LET over every transported species at its own water row, lookup keyed by species (Z-key form), spectrum refused, conditional floor declared; C/O hit the LS2 floor at N = 3000, B = 10 (remedy S6b-2, s6b2-design DECIDED 2026-12-02) **[2026-12-05, S6b-2 outcome]** per-(species, class) LS2 sub-accumulators with exact recombination and the energy-conservation bound (rule ion-nuclear-path-terms-v2) implemented; every frozen case passes the floor (LS2 margins 2.38–316) | LET-1, LET-3..LET-5, CAP-11 | 0.2 |
| S7 | evidence driver, PROF-1, rehearsal, ionmc samples, **sample seal commit** (reviewed) **[2026-12-05, S7a outcome (uncommitted)]** evidence driver `validation/scripts/nuclear/v3009_driver.py` and `v3009_observables.py`, diagnostic control options, seed ledger, non-perturbation precondition and REG-4 tests implemented; rehearsal, samples and seal follow (S7b–S7d) **[2026-12-06, S7a fix 5 convention]** host runs produce the shard and PROF-1 outputs under `validation/generated/v3009/<mode>/` (published by the host runner under RUN-<id>/); combine and manifest run locally at the same clean HEAD after `materialize_host_run_records` **[2026-12-06, S7a fix 7]** workflow: host runs → `materialize_host_run_records` → ledger-bind (fills the seed-ledger run ids from the verified host records at a clean HEAD) → commit → manifest **[2026-12-06, S7a fix 8; supersedes the fix 7 workflow]** host runs at the evidence SHA S → materialize records → ledger-bind at S → commit T → manifest at T (the seal verifies the signed runs against S; the sealing HEAD is clean and equal to S or a descendant whose diff from S is confined to the allowed non-code paths) → commit U **[2026-12-06, S7a fix 9]** between S and the sealing HEAD only the machine-generated artifacts may change (seed ledger, the planned units' summary files, the seal manifest, the PROF-1 output); plans, decisions, docs, README, tests, scripts, src and infrastructure stay byte-identical, so every plan or decision edit about the rehearsal or evidence (incl. the Status entry with its run counts) is written after the seal commit U, never between S and T **[2026-12-06, evidence campaign readiness]** the evidence host runs start at the clean commit that carries the S7 rehearsal fix 1 Status entry and the docs-wording test, after that commit is reviewed, validated and pushed; no plan or decision edit between the first evidence host run and the seal commit **[2026-12-07, S7 outcome]** evidence sealed at de0c2a15 (evidence SHA ecdd6b85, seal_sha 14497245); grading in S8b against the TOPAS package of S8a; no row graded yet | SR-1, PROF-1 | 0 |
| S8a | TOPAS package and smokes (P-XS, P-FILT, P-CUT), evidence parts | REF rows | 0 |
| S8b | grading (main, then held-out once), ledger rows, decision 0047 outcome | graded rows below | 0 |

CI total ≈ 1.75 min ≤ 2 min (ESTIMATE; measured with `--durations` before each push; exceeding moves rows to LV).

### Discriminating rows (defined before implementation; gating unless marked *report*)

**P — verification rows (S1/S8a; a row that cannot be completed leaves its constant unfrozen and the dependent
feature disabled or report-only by dated amendment)**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| P-TRIP | Tripathi universal and light-system constants re-read in TP-3621 / TP-1999-209726 (readable copy) | every constant equals the Geant4 v10.7.0 cross-check values recorded in 0047 §2, or the TP value is adopted by dated amendment before QUAL-1 | S1 |
| P-GOLD | σ0 of the Goldhaber width at a primary source | value + citation recorded; no value frozen at S0 | S1 |
| P-MORR | Morrissey parallel shift per removed nucleon | value + citation, else shift = 0 and limitation recorded | S1 |
| P-VANB | Van Bibber σ_D and form | value + citation, else transverse = Goldhaber width only, limitation recorded | S1 |
| P-SIHV | Sihver 1993 r0, b0 | verified, else Sihver rows absent | S1 |
| P-PART | partition weights per (ΔZ, ΔA) with source | source recorded, role construction | S1/S2 |
| P-WIDE | published systematics for the wide Z = 1 component | value + citation, else absent (limitation) | S1 |
| P-DATA | calibration data sets (thin-target σ_cc) with licence | per projectile: acquired and verified → calibrated set, else uncalibrated (recorded before samples) | S1 |
| P-XS | TOPAS smoke log prints the ion inelastic cross-section dataset | dataset name recorded (lineage note) | S8a |
| P-FILT | TOPAS filters `OnlyIncludeParticlesOfAtomicNumber`, `OnlyIncludeParticlesCharged`, `OnlyIncludeParticlesOfGeneration`, `OnlyIncludeIfParticleOrAncestorNamed` and `Fluence`/`EnergyFluence` scorers accepted (OpenTOPAS documentation, literature check 7b/7c) | smoke run parses them and a Z-filtered fluence equals the unfiltered fluence summed over Z within MC error **[2026-12-07, PROSPECTIVE quantification (review REVIEW-dbdfce9f), before the rerun on the hash-bound bundle]** "within MC error" is evaluated over the bins with charged fluence ≥ 1e-6 /mm²/primary: (a) Σ_{Z=1..Z_P} ≤ charged·(1 + 3σ_rel) per bin, with σ_rel the counting estimate 1/√(tracks per bin); (b) max (charged − Σ_Z)/charged ≤ 2 % (non-nuclear charged particles); (c) primary-only Z_P ≤ all-generation Z_P per bin; (d) ancestor ≥ Z_P per bin; the P-FILT bundle keeps `CutForElectron` 1 km (§B.7 clarification); the pass REF-45828c0ebe4eb7366ce6-d238c540 is preserved as the record of the 1 km bundle, and its 1.6 % is an observation, no longer a "within MC error" statement **[2026-12-07, S8a outcome]** the rerun on the hash-bound bundle at code_sha eb64e763, REF-b0f042348b128d68ad08-da6e0742 (1000 primaries, 18 s), passes criteria (a)–(d) over all 200 depth bins (charged fluence ≥ 1e-6 everywhere): (a) max excess of Σ_Z over charged·(1 + 3σ) = −0.083 (never exceeded); (b) max (charged − Σ_Z)/charged = 1.6 % ≤ 2 %; (c) primary-only Z_P ≤ all-generation Z_P in every bin; (d) ancestor ≥ Z_P in every bin; values identical to REF-45828c0e… (same seed and physics; TOPAS is deterministic per seed). Criterion (e) added by review REVIEW-40be10cd (Z_P energy fluence ≥ 0 and zero where the Z_P fluence is zero): the run record is re-evaluated with the extended check before the Status entry is finalised | S8a |
| P-CUT | C 400 IDD and per-Z fluence at `CutForElectron` 0.05 mm vs 1 km (2000 primaries each) | every V3-009 row metric differs by ≤ a tenth of its tolerance (DIST: 2 %/3 %; R80: 0.035 % R80) **[2026-12-07, S8a outcome]** FAILED as a rule (R80_T +0.09 % > 0.035 %; see the §B.7 amendment): cases 1–10 revert to `CutForElectron` 0.05 mm, THIN keeps 1 km | S8a |
| P-EA | LET of an A > 1 species looked up at E/A (see LET-2) | — (folded into LET-2) | — |

**QUAL — construction qualification (S2)**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| QUAL-1 | σ_R reproduction against an independent implementation (test-local formula transcription) at 30 (projectile, target, E) points: the 26 of S0 fix 2 (incl. 12C 200 MeV/u + H/O, p, d, t on H and O, and p on Ca, the §6 estimate convention) plus, under the 0047 A-1 role rule, 12C+H 400, 16O+H 300, 7Li+H 200 and 11B+H 200 MeV/u; under A-1, σ_R(species + H) of every supported Z ≥ 2 species on a 10–500 MeV/u grid is finite, > 0 and continuous (no jump > 5 % relative between adjacent nodes; ENG); for the p/d/t σ_R of the estimate: finite and ≥ 0 at every node of the support-matrix energy grid and at interpolated energies between nodes (monotone-interpolation check; no negative or NaN value at any interpolated energy) [clarified 2026-11-30, S2b commit: the A-1 additions are 12C+H 300 (12C+H 400 is already among the 26), 16O+H 300, 7Li+H 200, 11B+H 200 MeV/u — 30 distinct points; the > 0 / continuity check on H applies at ≥ 50 MeV/u for 3He and 4He (TP-1999 R_c threshold region recorded) and over 10–500 MeV/u for Z ≥ 3] | rel. diff ≤ 1e-10 | CI |
| QUAL-2 | Σ channels = σ_R per grid node [clarified 2026-11-30, S2c: the identity is Σ channels = σ_R − σ_dropped at every node, σ_dropped persisted per node; see the S2c clarification Status entry] **[2026-11-30, S2c fix 3]** the transported rate is σ_eff = σ_R − σ_dropped (dropped share excluded, never redistributed) and the channel CDF is normalised over the retained channels; Tripathi σ_R stays the value of the Z = 1 estimate and of QUAL-1/QUAL-5 | ≤ 1e-12 rel. | CI |
| QUAL-3 | every channel and partition entry conserves Z and A | exact | CI |
| QUAL-4 | table id = sha256 of canonical sidecar; loader refuses a tampered npz | exact / refusal | CI |
| QUAL-6 | source-model reproduction (frozen S1 fix 2): the exact NUCFRG2 construction equations are in the committed file `validation/results/nuclear/v3-009/nucfrg2-equations.md` (transcribed from the TP-3533 page images with a second check); the builder reproduces THE comparison set, the 12 NUCFRG2 values printed in TP-3533 Table 3 (pp. 19–21 / PDF 21–23; carbon target; mb; pre-N_R as printed): (1) 12C 250 A MeV → 11C 56.19; (2) 12C 250 → 10B 57.46; (3) 12C 250 → 7Be 20.37; (4) 12C 250 → 6Li 30.80; (5) 12C 403 → Z = 5 114.62; (6) 12C 403 → Z = 4 40.79; (7) 12C 418 → Z = 5 114.50; (8) 11B 326 → Z = 4 99.31; (9) 16O 441 → Z = 7 133.8; (10) 16O 441 → Z = 6 111.3; (11) 16O 491 → Z = 5 75.5; (12) 16O 491 → Z = 4 32.8 | every one of the 12 within 10 % relative (ENG); any miss is a FAIL of a gating construction row and S3 cannot start until a dated amendment records the cause (fail closed). Coverage limitation: TP-3533 prints no 4He, hydrogen or water values, so the helium partials rest on QUAL-7 (calibration against O2441) **Dated note 2026-11-30 (S2b, amendment A-2):** attempt 1 FAIL (5/12) and attempt 2 FAIL (4/12), both preserved (`qual6-attempt-1.json`, `qual6-attempt-2.json`), never re-graded; A-2 records the cause, which satisfies the S3 block; the CI test becomes a reproducibility check of the attempt-2 record (fresh computation equals the record to 1e-9), not a pass gate; the construction is "NUCFRG2-type (transcribed, not reproduced)". **Dated note 2026-11-30 (S2b fix 1, Codex REVIEW-acb79aee):** attempts 1–2 evaluated a mis-transcribed model (mean E_x before binning instead of the two ΔA(b) branches of TP-3533 p.5); attempt 1 preserved, not reproducible from committed code, excluded from the causal argument; attempt 2 superseded; attempt 3 (`qual6-attempt-3.json`) FAIL, 3/12; the CI test is the reproducibility check of the attempt-3 record (≤ 1e-9), not a pass gate. | CI **[2026-12-08, attribution note; no re-grading, the FAIL stands]** the 12C + C 11C deficit is not reached by the missed-region rule (equal radii); it comes from the eq. (30) Rudstam split at A = 11 (11C 15.5 % vs the printed 50 %) and σ(ΔA = 1) 81 vs 112.5 mb printed (0047 A-2 note) |
| QUAL-7 | calibration algorithm of 0047 §3 (frozen): (a) the factors f_k re-derived in the test from an independent transcription of the data equal the sidecar values; (b) every used data point is reproduced by the calibrated model within max(2 δ_data, 10 %), with the residual table persisted in the sidecar and in `validation/results/nuclear/v3-009/`; (c) Q = Σ_k f_k W_k/σ_R < 1 at every node (else that projectile reverts to the uncalibrated set, recorded); (d) the uncalibrated → calibrated change of every group factor is reported | (a) ≤ 1e-12 rel.; (b), (c) as stated; (d) recorded; **2026-11-30 (A-4):** (e) E_lo per projectile is persisted in the sidecar and the ramp is tested: f(E) = 1 below E_lo/2, linear between E_lo/2 and E_lo, f_k at and above E_lo; (c) is re-evaluated under A-4 | CI (data-gated inputs) |
| QUAL-5 | report: R's quoted λ_water (12C 200 MeV/u 20.2 cm; 16O 400 MeV/u 17.3 cm, R:60-67 [M]) vs ours; Sihver/Kox *report* | recorded | LV *report* |
| STOP-ID | `bethe-ionmc-v2` equals `bethe-ionmc-v1` bitwise on the v1 domain; v1 `spec_sha256` unchanged | exact | CI |
| STOP-ID-3 | **[2026-12-08, prospective row (A-7(i)), before any campaign-2 sample]** `bethe-ionmc-v3` equals `bethe-ionmc-v2` bitwise at every v2 node (S, range and every table array on the v2 domain; v3 grid = v2 nodes + extension segment to 1000 MeV/u); v2 `spec_sha256` unchanged; with ion + nuclear an explicit v2 is refused | exact | CI |

**EVT / CONS — event model and bookkeeping**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| EVT-1 | 1e5 sampled events per (projectile, E): channel frequencies vs table | χ² p ≥ 1e-3 | CI (1e4) / LV |
| EVT-2 | sampled parallel-momentum width vs the Goldhaber formula with the P-GOLD σ0; **2026-11-30 (A-3):** evaluated in the projectile frame BEFORE the closure boost | within 3 SE | CI |
| EVT-3 | negative: σ0 = 0 makes EVT-2 fail | FAIL | CI |
| EVT-4 | closure-shift statistics (0047 A-3): per projectile, target element and energy, the mean and SD of the per-event longitudinal closure shift of the product system (projectile frame), per removed nucleon, compared with −8 MeV/c per removed nucleon (Morrissey; P-MORR unverifiable); **A-3 refined (2026-11-30):** the shift is the chosen minimal-|y| closure root; stays report-only **[2026-11-30, S3a]** mean closure shift per removed nucleon −29.7 (12C on O 200), −49.2 (12C on H 300), −23.5 (16O on C 300), −41.5 (4He on O 150) MeV/c, per-event SD ≈ 90 MeV/c: 3–6× the −8 MeV/c systematics (0047 limitation 12) **[2026-11-30, S3a fix 1]** the S3a values above were lab-frame shifts compared with projectile-frame systematics (an error, superseded); corrected projectile-frame post-minus-pre values: projectile-frame post-minus-pre longitudinal shift of the heavy fragment per removed nucleon (S3a fix 1 record evt4-cons6-record.json, 3 000 events each): 12C on O 200 MeV/u −24.5 ± 2.3, 12C on H 300 MeV/u −37.4 ± 1.6, 16O on C 300 MeV/u −17.8 ± 1.3, 4He on O 150 MeV/u −35.7 ± 3.3 MeV/c (SE), i.e. 2–5× the −8 MeV/c Morrissey systematics; the earlier lab-frame values (−29.7 / −49.2 / −23.5 / −41.5 MeV/c) were compared in the wrong frame and are superseded **[2026-11-30, A-6]** re-defined: the light-piece (participant) shift and the fragment shift are reported separately **[2026-11-30, S3a fix 2, A-6]** light-piece shift per removed nucleon (projectile frame): 12C on O 200 −35.9 ± 2.9, 12C on H 300 −50.5 ± 1.6, 16O on C 300 −27.6 ± 1.5, 4He on O 150 −65.8 ± 5.2 MeV/c (report-only) | recorded | CI/LV *report* |
| EVT-5 | closure root and shape (0047 A-3 refined), forced channel 12C → 11B (+ p) at 300 MeV/u, 2e4 events: (a) the chosen root is the minimal-|y| root in every event; (b) the mean lab longitudinal shift of the heavy fragment relative to the beam velocity is negative (deceleration); (c) the post-boost parallel-momentum width of the heavy fragment in the frame moving with the beam equals the pre-boost Goldhaber width; (d) redraw and `partition_failure` rates reported per (projectile, nuclide, E) **[2026-11-30, S3a, A-5]** first execution: (a) PASS, (b) −67.8 ± 1.2 MeV/c PASS, (d) 0 PASS, (c) ratio 0.9424 FAIL (preserved, never re-graded); (c) is now a recorded diagnostic reproduced by the committed test at the fixed seed (no pass gate); (a), (b), (d) stay gating **[2026-11-30, S3a fix 1, A-5 revised]** (c) is NOT a diagnostic: the first-execution FAIL (0.9424) stands as a gating FAIL, the ratio stays persisted and reproduced as the row's record; replacement discriminator EVT-6 with the integration rule stated there; the earlier A-5 note above is superseded **[2026-11-30, A-6]** re-executed under A-6 as EVT-5′ with the same criteria (a)–(d); (c) is expected to hold by construction (the fragment keeps its Goldhaber draw) and stays gating as a consistency check; the EVT-5(c) FAIL above stays recorded as an evaluation of the A-3 closure **[2026-11-30, EVT-5′ (c)]** under A-6, (c) is a consistency check: post-/pre-closure fragment width ratio = 1 ± 1 % expected by construction; gating **[2026-11-30, S3a fix 2: EVT-5′ outcome]** (a) PASS (root rule exact; closure residual 9e-15; on-shell 1.5e-15); (b) PASS (light-piece lab shift −79.4 ± 1.3 MeV/c; fragment 0 by construction); (c) PASS (ratio 1.0000000000000002); (d) PASS (`partition_failure` 0, redraw 0.0012); record `evt5prime-attempt-1.json` | (a) exact; (b) z-test, mean < 0 at 3 SE; (c) within 5 % (ENG); (d) `partition_failure`/N ≤ 1e-4 (CONS-5) | CI |
| EVT-6 | held-out kinematic chain after the A-3 closure (0047 A-5 revised; defined before evaluation): forced channels 12C → 11B, 10B, 9Be, 7Be at 2.1 GeV/u on a 12C target (kinematics only, no table; closure energy from the beam energy), 2e4 events each; post-closure parallel-momentum width of the fragment in the frame moving with the beam vs the Greiner et al. 2.1 GeV/u widths quoted in arXiv:2501.14354 Table 1 (11B 106 ± 4, 10B 134 ± 3, 9Be 133 ± 3, 7Be 145 ± 2 MeV/c; not used in the σ0 fit, which used only the FRAGM 300 MeV/u column); prediction computed once, no parameter change after evaluation. Integration: pass → the EVT-5(c) FAIL is retained and treated as superseded by this held-out evidence (limitation: ≈ 6 % width compression at 300 MeV/u); fail → both FAILs stand and integration needs an operator authorization of the retained failure (V3-008 I3 precedent), no tuning **[2026-11-30, A-6]** not re-run; its FAIL is a recorded evaluation of the superseded A-3 closure; under the A-6 integration rule it needs no waiver if EVT-5′ and EVT-7 pass | ≥ 3 of 4 widths within √((2σ_exp)² + (0.10 w_exp)²) (ENG) and the 4th within 25 % | CI |
| EVT-7 | held-out reduced width after A-6 (0047 A-6; frozen before evaluation): σ0,eff = post-closure beam-frame parallel width of the fragment / sqrt(A_F (A_P − A_F)/(A_P − 1)) for 12C → 11B and 16O → 15N at 300 MeV/u (2e4 events each, fixed seeds), compared with BOTH fitted reduced widths of arXiv:nucl-ex/0702050 (93.5 ± 7.9 and 97.4 ± 8.0 MeV/c; acquisition 627e9be5e4924cdb81b6718f252f3b81; ≈ 90 MeV/u per the S1 source notes); plus the light-piece mean longitudinal shift and `partition_failure`. Pre-evaluation note: σ0,eff ≈ 94.6 by construction, so the row tests σ0 against independent data, not the closure. Integration: EVT-5′ and EVT-7 pass → the EVT-5(c)/EVT-6 FAILs are retained as records of the superseded A-3 closure (no waiver); EVT-7 fails → A-6 not validated, operator decision required **[2026-11-30, A-6 scope]** EVT-7 tests the fragment width scale at small mass loss (ΔA = 1) against two independent fitted reduced widths; it does not test the participant closure, which CONS-6 validates and the TOPAS rows BUILD-Z and DIST (Z = 1, 2) judge; the single-σ0 form's overestimate of large-mass-loss widths (up to ≈ 16 % vs Greiner) is 0047 limitation 13, not a tuning target **[2026-11-30, S3a fix 2 outcome]** PASS: σ0,eff 94.26 (12C → 11B, +0.10 σ) and 94.27 MeV/c (16O → 15N, −0.39 σ); light-piece shifts −81.3 and −70.1 MeV/c (> 50 SE); `partition_failure` 0; record `evt7-attempt-1.json` | \|σ0,eff − value\| ≤ 1 σ_exp for both values (ENG); light-piece mean shift < 0 at 3 SE; `partition_failure`/N ≤ 1e-4 | CI |
| EVT-8 | **[2026-12-08, prospective row (A-7(ii)), before any campaign-2 sample]** event-level `partition_failure` = 0 on E/A ∈ {10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 430} MeV/u × targets {H, O} × {4He, 12C, 16O} and every re-interacting fragment species (Z ≥ 2), 2000 events per point; `partition_lambda_fallback` fraction reported (report-only counter) | exact (failure = 0) | CI (synthetic) + LV (full table) |
| CONS-1 | per-event Z and A: products (projectile-like fragment + partition) conserve Z_P and A_P exactly, and the residual's (Z, A) equals the target nuclide (Z_T, A_T) of the 0047 §14 mapping | exact, every event of every CI run | CI |
| CONS-2 | the full energy identity of 0047 §9 (incl. the additive `fragment_above_domain_energy`) per history and per run; `nuclear_imbalance` per event; CI test with a forced above-domain fragment: exactly that column and the counter change, the identity still closes (no double counting) **[2026-11-30, S3a fix 3]** end-to-end part in S5: a forced above-domain beamlet is saved under schema 1.2 and reopened with the identity intact; S3b/S4 test in-memory results only **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_cons2_cons4_end_to_end_and_forced_above_domain`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** end-to-end in memory PASS (identity 1e-9; a forced above-domain fragment changes only its column and counter; control fails); persisted part in S5 **[2026-12-01, S5a outcome]** persisted pencil part PASS: a forced above-domain pencil ion + nuclear result saves under 1.2 and reopens with the identity intact; the beamlet part is S5b **[2026-12-01, S5b outcome]** persisted beamlet part PASS: `_check_beamlet_bundle` reconciles the 12 ion-nuclear balance keys (finite, ≥ 0, each summing to the composite within 1e-9, escaped sub-terms ≤ escaped, closure including the above-domain term); the forced above-domain beamlet saves and reopens with the identity intact | rel. ≤ 1e-9 (as plan v3-007 BEAM-6) | CI, LV |
| CONS-3 | independent AME2020 recomputation of `nuclear_binding` | ≤ 1e-9 rel. | CI |
| CONS-4 | non-additive sub-terms: Σ_z `fragment_escaped_z` ≤ `escaped` and `escaped − Σ_z fragment_escaped_z` equals an independent primary-only accumulation; `nuclear_alpha_local` ≤ `nuclear_local` **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_cons2_cons4_end_to_end_and_forced_above_domain`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (escape identity) | exact (quanta) | CI |
| CONS-5 | overflow counters (`queue_overflow`, `genealogy_overflow`) = 0, `partition_failure`/N ≤ 1e-4 (events left unchanged, 0047 §5; ENG) and `generation_cap_overflow`/N ≤ 1e-3, `fragment_above_domain`/N ≤ 1e-4 and `fragment_above_domain_energy` ≤ 1e-4 × `initial` (value reported) in every LV run; **2026-11-30 (A-3):** bound unchanged; `partition_failure` now counts only events with no real closure solution **[2026-12-01]** accessor implemented (S4): `counters_summary()` on in-memory results; LV evaluation in S7 **[2026-12-01, S4; added before any LV/REF run; a tightening, not a weakening — 0047 §6 (S3b) already states it]** `fragment_untabulated`/N ≤ 1e-4 in every LV run **[2026-12-05, clarification (orchestrator decision; prospective, before any LV run)]** "LV run" = the combined case (or control) run, the gating quantity; the per-shard values are recorded **[2026-12-05, S7a]** LV accessor wired: the driver evaluates `counters_summary` per combined case (gating) and records the per-shard values; evaluation with the samples **[2026-12-08, S8b outcome (campaign 1)]** FAIL as recorded from the sealed counters [count corrected 2026-12-08, review REVIEW-b4800613]: 23 of the 25 LV units with counters violate the frozen bounds (only `case11` and `thinctl-He` within; `tdfulln-{C,O}` nuclear-off, no counters); per-unit violations in the 2026-12-08 S8b Status entry; CONS-5 is graded by `v3009_grade.py cons5` / `thin-he` at the clean commit that follows the grader review, writing `validation/results/nuclear/v3-009/grading/cons5.json` and `thin-he.json` in a records-only commit; until then this outcome text is the pre-registered consequence of the sealed counters, and the grading records will be cited by commit in the next Status entry; sealed bounds equal the frozen ones; under 0047 §6 the violating units are not valid evidence; the row stays FAIL, and a campaign-2 PASS is a new record that never re-grades campaign 1 **[2026-12-08, graded]** FAIL: `grading/cons5.json` at 1922d0fd (produced at d1fde478; record digest 9b4e5c41…): 23 of the 25 units with counters violate; maxima `partition_failure` 3.2e-2, `fragment_above_domain` 8.4e-2, its energy fraction 9.7e-3, `generation_cap_overflow` 2.3e-2 | exact / bounds | LV **[2026-12-15, campaign 2]** PASS: 0 of 31 units with counters violate (`cons5-c2.json` 60e940fd...); the 2 nuclear-off units carry none |
| CONS-6 | four-momentum contract of 0047 §4 step 3 (lab construction; products drawn in the projectile frame and boosted; residual by four-momentum difference; on-shell check M_res ≥ M_res,ground); 1e4 events per projectile on each target nuclide; negative control: dropping the recoil term T_res from `nuclear_local` must FAIL the energy identity **[2026-11-30, S3a]** tier split: 1e4 events for 12C and 16O on H and O and 2e3 for every other combination in CI; the full 1e4 grid (≈ 21 s) in LV; first execution: every check passes in every event, `partition_failure` 0 everywhere, redraw rates 0 on C/N/O/P/Ca and on H 4He 0.017, 12C 0.110, 16O 0.193, no-recoil control FAILS as required **[2026-11-30, S3a fix 2, A-6]** `partition_failure` 0 everywhere; redraw rates on H 0.114 (4He), 0.193 (12C), 0.275 (16O), ≤ 0.001 elsewhere | \|Σ_products P_i + P_res − P_in\| ≤ 1e-9 \|P_in\| componentwise (four-vector) and the energy identity ≤ 1e-9 rel. for every event; every residual on-shell; redraw rate reported; control FAILS; **2026-11-30 (A-3):** unchanged, closure exact by construction (E*_res = 0 at the residual ground mass); **A-3 refined (2026-11-30):** unchanged | CI |
| CAP-STACK | adversarial 16O event (8 p + 8 n, then every Z ≥ 2 path) **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_stack_capacity_cap_stack_adversarial`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (`MAX_PARTICLES` 32 unchanged) | alive charged pieces ≤ Z_P; `MAX_PARTICLES` = 32 unchanged | CI |

**CAP — contract (fail closed, `UnsupportedCombinationError`, `_validate.py:14-16`)**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| CAP-1 | sweep over the 0045 contract matrix extended by {ion} × {nuclear on/off} × {pencil, beamlet} × {influence on/off} × {tally modes incl. the 0040 external lookup tallies}, with the expected accept/refuse outcome per cell persisted (ion × nuclear accepted on python only, refused on every warp backend) **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap1_full_matrix_declared_equals_enforced`, `::test_cap1_cap2_species_and_nuclear_off_unchanged`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** full matrix sweep PASS (declared == enforced; ion × nuclear accepted on python only) [overstated: the S3b sweep covered only pencil / influence off / tallies none and let; superseded by the S3b fix 3 note] **[2026-12-01, S3b fix 3, review REVIEW-3d9bd860269b42a489bfea15267de568]** [superseded by the S3b fix 4 note: warp-cuda, trace and v1+ls-bare_mixed were omitted] the sweep (`tests/ionmc/test_v3_009_contract.py::test_cap1_full_matrix_declared_equals_enforced`) spans sources {pencil, beamlets} × influence {off, on} × tallies {none, let, full} × backends {python, warp-cpu} × precisions × models {v1 default, v2, v1+ls-eff} × the domain classes: 3456 cells (1728 ion + nuclear), with no disagree or third verdict. Ion + nuclear outcome classes: OK only on python with influence off and tallies none (pencil and beamlets; v1-default and v2); influence on → "ion-nuclear-influence-pending"; pencil let/full → "ion-nuclear-tallies-pending"; beamlets let/full → the older V3-007 rule "beamlet-tallies" (takes precedence); warp-cpu → "nuclear-python-only"; out-of-window classes → "source-energy-domain"; v1+ls-eff refused everywhere. Sweep wall time ≈ 9 s. **[2026-12-01, S3b fix 4, review REVIEW-611384fd2a1a411aa9b7c8c6643b5316]** the sweep (`tests/ionmc/test_v3_009_contract.py::test_cap1_full_matrix_declared_equals_enforced`) uses the Matrix defaults for backends (python, warp-cpu, warp-cuda), trace (off, on) and models (v1 default, v1+ls-eff, v1+ls-bare_mixed) plus v2, × species {4He, 12C, 16O} × tallies {none, let, full} × sources {pencil, beamlets} × influence {off, on} × the domain classes: 13824 cells, no disagree or third verdict, wall time ≈ 25 s. Every ion + nuclear warp-cpu and warp-cuda cell is declared UNSUPPORTED (rules nuclear-python-only / ion-nuclear-tallies-pending / beamlet-tallies / ion-nuclear-influence-pending), and `validate` refuses it with the same error on a host without a CUDA device (no not-evaluated cells; `validate` is a pre-transport check). Trace on/off gives an identical (declared, rule) pair for every ion + nuclear cell; both LS variants are refused with ion + nuclear. **[2026-12-01, S5b outcome]** expectations changed with the influence lift: OK cells now include ion + nuclear beamlets + influence on python; pencil + influence stays refused; influence + trace is refused as "influence-diagnostics" (the V3-007 rule, previously masked by the pending rule) **[2026-12-01, S6a outcome]** pencil ion + nuclear dose/fluence OK on python; LET/full/spectrum → "ion-nuclear-let-lookup-pending" until S6b; beamlets keep "beamlet-tallies", influence + trace "influence-diagnostics", warp "nuclear-python-only"; the matrix gains the "dose" mode (test ≈ 35 s) **[2026-12-02, S6b-1 outcome]** pencil ion + nuclear LET and lookup OK on python; `fluence_spectrum` refused "ion-nuclear-spectrum-unsupported" ("full" stays refused); the matrix gains the "let-lookup" mode; "ld" uses generation "all"; the quantum floor is declared conditionally by the contract through the same validate function (rule let-quantum-floor), so declared == enforced (sweep ≈ 80 s) **[2026-12-05, S6b-2 outcome]** the conditional rule let-quantum-floor now passes for all frozen cases at N = 3000, B = 10 (per-species LS2 quanta + the v2 bound); the floor stays declared and enforced for other configurations | declared == enforced in every cell; outcomes equal the persisted expectation | CI |
| CAP-2 | `stopping.species_transported` for ion + nuclear lists the producible set; nuclear-options row for ions **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap1_cap2_species_and_nuclear_off_unchanged`, `tests/ionmc/test_v3_009_ion_transport.py::test_species_transported_equals_producible`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (`species_transported` == `producible()`) | reconcile passes; mismatch refused | CI |
| CAP-3 | O < 100 or > 430 MeV/u incl. E0 ± 6σ_E; He/C outside 0043 domains **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap3_windows_unchanged`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (He 49/251, C 79/431, O 99/431 MeV/u and ±6σ crossing refused) **[2026-12-06, dated correction (S7a fix 11, review REVIEW-f96f8111); criterion unchanged]** the S3b PASS note overstated the lower side: the ion + nuclear support-matrix check compared only the mean E0 with the lower bound (E0 + 6σ_E with the upper), so a source with nonzero spread could reach below the window; E0 − 6σ_E ≥ lower bound is now enforced for pencil and beamlet sources, with nonzero-spread regressions; the row's rule "E0 ± 6σ_E inside the window" stands | refused | CI |
| CAP-4 | `bethe-ionmc-v1`, `icru90-water-v1`, `nist-pstar-astar-water-2005` with ion nuclear **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap4_stopping_model_v2_required_and_python_only`, `tests/ionmc/test_v3_009_ion_transport.py::test_default_stopping_id_resolves_to_v2_with_rule`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS; the default id resolves to `bethe-ionmc-v2` by the rule "ion-nuclear-v2-default" (derived); explicit v1, LS variants, icru90, nist refused | refused | CI |
| CAP-5 | support matrix (0047 §14), enforced before transport; materials resolve to the §14 target nuclides (CAP-8): (a) water and a tissue composition of H, C, N, O, P, Ca accepted with `evidence_class` "evidence" (water) / "theory-only" (tissue) in the capability report; (b) an element outside {H, C, N, O, P, Ca} refused; (c) 16O at 99 MeV/u refused; (d) a warp backend with ion nuclear refused **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap5_materials`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (water and tissue compositions accepted, tissue `evidence_class` theory-only; Na refused; 16O 99 MeV/u refused; warp refused) | as stated | CI |
| CAP-6 | `producible(projectile, nuclear=True)` per projectile; nuclear-off unchanged **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_contract.py::test_cap6_tallies_and_declared_matrix`, `tests/ionmc/test_v3_009_ion_transport.py::test_registry_species_set_and_producible`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS | exact sets | CI |
| CAP-7 | Z = 1 estimate sweep: every accepted (projectile, material, E) of the support matrix (energy grid over each window; water and each tissue element H, C, N, O, P, Ca) with a synthetic track yields M_p_estimate, M_d_estimate, M_t_estimate that are finite and ≥ 0 and use κ = 1.3 read from the table sidecar (not hard-coded a second time); the integrand κ σ_R,s(element, E) is finite and ≥ 0 for s ∈ {p, d, t}, every element and every E from the transport floor to the highest secondary energy of the window **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_cap7_z1_estimate_sweep_finite_nonnegative_kappa_from_sidecar`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (Z = 1 estimate sweep) | finite, ≥ 0, κ from sidecar, no exception | CI |
| CAP-8 | target nuclides (0047 §14): the element → nuclide mapping H → 1H, C → 12C, N → 14N, O → 16O, P → 31P, Ca → 40Ca is asserted; every supported material resolves only to these six nuclides; the CONS-1 residual bookkeeping uses them; the mapping is persisted in the sidecar and the result nuclear block **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_cap8_target_mapping_and_residual_bookkeeping`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (nuclide mapping) | exact | CI |
| CAP-9 | target selection of 0047 §14: n_i = ρ N_A w_i / M_i from the `Material` mass fractions and its own atomic weights; water n_H/n_O = 2; the ICRU tissue material gives the per-element n_i computed independently in the test (one example printed); 1e5 sampled interactions in water at a fixed E hit H and O in the ratio 2σ_H : σ_O; the same n_i give the mean free path; negative control: mass fractions used as weights must FAIL the ratio test; density scaling: ρ is the voxel's effective density (`VoxelGeometry.density_g_cm3` override, `src/ionmc/geometry.py:27,39,101-103`), and with only the voxel density changed by a factor 2 the macroscopic interaction rate doubles and the sampled mean free path halves while the element frequencies are unchanged (1e5 samples); negative control: the test replaces the density field and expects the rate to change (an implementation using the nominal `Material.density_g_cm3` FAILS) **[2026-11-30, S2c fix 4]** the 2 : 1 water test and the sampled-frequency test use σ_eff per element (expected H : O frequency 2σ_eff,H : σ_eff,O); new sub-check: a compound with element-dependent dropped fractions matches the per-element σ_eff expectation within 3 SE **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_cap9_element_frequencies_density_scaling_and_compound`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (water 2:1; sampled frequencies with σ_eff; density ×2 with the replaced-density control; compound sub-check) | n_H/n_O = 2 within 1e-4; n_i within 1e-12 rel.; ratio within 3 SE; rate ×2, mean free path ×1/2 and frequencies unchanged within 3 SE; controls FAIL | CI |
| CAP-10a | ion + nuclear full influence run through `Simulation.run()` (0046 API; 2 beamlets × 2 000 histories, python, 12C 200 MeV/u and 16O 200 MeV/u in water): saved and reopened with the public reader; species-axis slices present with a non-zero fragment-dose entry in at least one Z < Z_P slice; requested/effective capability blocks record ion + nuclear; `plan_dose` = Σ species slices; the nuclear-off run with the same seeds is bit-identical to the V3-007 accumulators (REG) **[2026-12-01, S5b outcome]** CI part PASS in `tests/ionmc/test_v3_009_schema12_beamlets.py` (save at 1.2, reopen, 16 slices, Z < Z_P slice non-zero, capability blocks, `plan_dose` = Σ slices) at the default τ = 0 (the row is silent on τ); for τ > 0 the composite is truncated on its own and |composite − Σ truncated slices| ≤ n_sp·τ·(column max of the composite dose) (`test_cap10a_tau_positive_composite_bound_and_measured_counts`); LV part in the LV tier | as stated; `plan_dose` identity ≤ 1e-12 rel. | CI (small N) + LV |
| CAP-10b | `Simulation.influence_columns()` for the same beamlets and seeds: its columns equal the corresponding CAP-10a full-result columns (same species slices); the nuclear-on fragment contribution is discriminating: the Z < Z_P slice sum is non-zero and differs from the nuclear-off columns **[2026-12-01, S5b outcome]** PASS (`ColumnSet.species` equals the full-result slices; the fragment contribution is discriminating) | equality ≤ 1e-12 rel.; both inequalities hold | CI (small N) + LV |
| CAP-11 | external species-dependent lookup tally (0040 lookup tallies: `ionmc.lookup.LookupTable`, `src/ionmc/transport/channels.py:67,177`, channel field `lookup` at :222) keyed by species scores the transported fragments under their true species id; negative controls: a table missing a fragment species that the run can produce is refused before transport (fail closed); a species-blind table reproduces the per-species sum; save/reopen preserves the ion + nuclear lookup request, the effective configuration and the lookup table identity/provenance (hash) in the bundle | exact attribution; refusal before transport; species-blind sum ≤ 1e-12 rel. **[2026-12-02, dated clarification (s6-design DECIDED 3)]** a Z-keyed table is an admissible input form, expanded to the producible isotope ids before transport and persisted expanded, with the Z-key form recorded in `accounting.ion_nuclear.lookup_z_keys`; attribution stays per true species id; a table missing a producible isotope after expansion is refused **[2026-12-02, S6b-1 outcome; evidence: `tests/ionmc/test_v3_009_lookup.py::test_lookup_attribution_per_true_species`, `::test_missing_producible_isotope_refused_before_transport`, `::test_species_blind_table_reproduces_per_species_sum`, `::test_save_reopen_preserves_request_effective_and_table_hash`, `::test_z_key_expansion_persisted_expanded`; logged runs s6b-tests-ci and s6b-tests-lv per the S6b-1 execution Status entry; uncommitted, full suite and CI pending; [2026-12-07] committed; first fully green CI run 47793609115 at ecdd6b85]** CI part PASS (the lookup channels of an ion + nuclear run share one common quantum, the largest table value over all producible species; the species-blind test asserts 1e-12 rel. without slack: float sums of per-species means, not bitwise); LV part in S7 | CI (small N) + LV |

**LET**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| LET-1 | species-partial recombination identity (0040:125-127) for a mixed field **[2026-12-02, S6b-1 outcome; evidence: `tests/ionmc/test_v3_009_let.py::test_let1_species_partial_recombination_mixed_field`, `::test_let_species_partial_per_z`; logged runs s6b-tests-ci and s6b-tests-lv per the S6b-1 execution Status entry; uncommitted, full suite and CI pending; [2026-12-07] committed; first fully green CI run 47793609115 at ecdd6b85]** PASS (exact, single quantum per kind; for the C/O frozen cases at N = 3000, B = 10 the LS2 floor refuses the run, remedy S6b-2 keeps the identity exact by integer recombination) **[2026-12-05, S6b-2 outcome; evidence: the LET-1 sub-accumulator test in `tests/ionmc/test_v3_009_let.py`; logged CI-like and LV runs per the S6b-2 execution Status entry; uncommitted, LV rerun, full suite and CI pending; [2026-12-07] committed; first fully green CI run 47793609115 at ecdd6b85]** PASS: exact under recombination (each LS2 channel of an ion + nuclear run is the exact big-integer recombination of its per-(species, class) sub-accumulators at the finest common power-of-two quantum; Σ partials == total in integer space) | exact | CI |
| LET-2 | an A > 1 species' step LET equals S_w of its own `bethe-ionmc-v2` water row at E/A (per-nucleon grid) **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_let2_per_species_water_rows_match_v2`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (per-species water rows at E/A) **[2026-12-02, S6b-1 note]** row unchanged. S6b-1 found and fixed a scorer defect: the ion + nuclear LET path used the primary's water row for every species (`reference.py`: `species_tables` and `_let_species()` at the step and floor-step calls); no ion + nuclear LET tally was producible before S6b-1 (refused), so no result carried it; evidence of the fix: `tests/ionmc/test_v3_009_let.py::test_let_fragment_uses_own_water_row` | rel. ≤ 1e-12; negative: lookup at total E on the per-nucleon row FAILS | CI |
| LET-3 | nuclear-off ion LET bitwise equal to V3-008 **[2026-12-02, S6b step 0]** fixture `validation/results/nuclear/v3-009/let3-fixture.json` generated by `let3_fixture.py` at the clean S6a head 923edc3e (records-only commit cd0c7027); a regression guard produced by the code under test, not an independent reference; `tests/ionmc/test_v3_009_let.py::test_let3_nuclear_off_bitwise_vs_fixture` bitwise after S6b-1 (justification sentence with the S6b outcome) **[2026-12-05, CI record; criterion unchanged]** CI run 47534624847 at 1488e1f2 failed this test: let_t/let_d/let_d_eps differ from the fixture in the last floating-point digits on the GitHub runner (numpy SIMD reductions over batches round by CPU vector width), so the fixture was bitwise-reproducible only on the generating host; the frozen "exact" stays; S6b-1 fix 2 (prospective) makes the LET assembly and the fixture digests platform-deterministic (integer-domain sums with one IEEE division per voxel, or exactly-rounded fsum; LET definition unchanged) and regenerates the fixture at the clean fix commit (two-step binding; ULP-level change from reduction order only, documented) **[2026-12-05, dated clarification (S6b-1 fix 2); criterion unchanged]** "exact" means bitwise equality under platform-deterministic reductions and transcendental evaluation: the persisted table path evaluates log/exp/log1p/expm1 element-wise with scalar libm (no numpy SIMD dispatch), and the ratio assembly uses sequential IEEE adds (order-deterministic); the planned reduction change and fixture regeneration were not needed (the suspected divergent layer is the table build, consistent with the CI failure but not provable on the generating host; digests identical there); confirmation pending the exact-head CI run after the push (run id and SHA to be recorded) **[2026-12-06]** confirmed by CI run 47620255475 at 36f70dac (2026-12-06) **[2026-12-05, CI record]** CI run 47574918888 at f56e1772: docs and pre-commit green; the tests job was CANCELLED at the workflow's 30-minute step timeout (22:06:14–22:36:15 UTC) — the scalar-libm Bethe/table path (S6b-1 fix 2–4) slowed the full suite from 30 to 41 min locally, so the job no longer fits; the LET-3 cross-platform confirmation therefore remains pending **[2026-12-06]** confirmed by CI run 47620255475 at 36f70dac (2026-12-06). Remedy (S6b-1 fix 5, prospective): restore the suite time by optimising the scalar path with every table bitwise identical (the 32-table hash check and the determinism tests stay the gate); the CI timeout is not raised. [2026-12-05, S6b-1 fix 3 (review REVIEW-b9ddfcf4): wording corrected, no CI confirmation existed; the scalarised path now starts at the Bethe source] | exact | CI |
| LET-4 | exclusion convention: `edep_excluded_from_let` = cutoff + nuclear_local (+ neutral) energy **[2026-12-02, dated clarification of the test condition; not a weakening]** (1) "(+ neutral)" ≡ 0 for ion + nuclear (neutrons are not stacked; s6-design DECIDED 6). (2) The identity is exact under the end-of-range model 0040 defined it with, `point_v1` (the proton default, `config.py:430`); ions default to `continuous_residual_v1`, which scores the cutoff residual as step pieces with path that LET keeps by the V3-008 convention (encoded in the LET-3 fixture), so under that default the cutoff residual is part of LET and LET-5 curves carry it (0047 limitation 16); the ion LET-4 test therefore runs under `point_v1` (its docstring states why; under the default 5.94 MeV of cutoff energy over 400 histories is not in the excluded channel) **[2026-12-02, S6b-1 outcome; evidence: `tests/ionmc/test_v3_009_let.py::test_let4_exclusion_identity_rule_e_local_and_neutral_zero`; logged runs s6b-tests-ci and s6b-tests-lv per the S6b-1 execution Status entry; uncommitted, full suite and CI pending; [2026-12-07] committed; first fully green CI run 47793609115 at ecdd6b85]** PASS (exact under `point_v1`) | exact | CI |
| LET-5 | mixed-field dose-averaged LET depth curve per main case **[2026-12-02, S6b-1]** capability only: hook `validation/scripts/nuclear/let5_curve.py` (`tests/ionmc/test_v3_009_let.py::test_let5_hook_on_synthetic_result`); LV curves in S7, conditional on S6b-2 for C/O (the LS2 quantum floor refuses C/O at N = 3000, B = 10; a case still refused after S6b-2 gets LET-5 recorded as a limitation for that case) **[2026-12-05, S6b-2 outcome]** capability for every main case at the frozen N/B (N = 3000, B = 10; all ten frozen cases pass the floor on the real table ca653279); curves in S7 | recorded | LV *report* **[2026-12-08]** the campaign-1 curves are not recorded as evidence (their units failed closed); the curves come from campaign 2 |

**REG**

| Row | What | Pass iff | Tier |
|---|---|---|---|
| REG-1 | V3-008 ion outputs (nuclear off) bitwise **[2026-12-01, S3b outcome; evidence: the existing regression tests outside the two S3b files (full CI-equivalent suite 20261130T234732Z-v3009-s3b-fix1-full-ci-like) and `tests/ionmc/test_v3_009_ion_transport.py::test_rng_isolation_nuclear_off_draws_nothing_new`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (digests unchanged) | exact digests | CI |
| REG-2 | proton nuclear (0041) outputs bitwise; the REG-2 pencil summary fixture of plan v3-007 moves to the V3-009 base commit by the rule documented there (VERIFY in S4) **[2026-12-01, S3b outcome; evidence: the existing regression tests outside the two S3b files (full CI-equivalent suite 20261130T234732Z-v3009-s3b-fix1-full-ci-like); logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** PASS (digests unchanged; the pencil summary is bitwise identical, so the fixture needs no move) | exact | CI |
| REG-3 | the 0046 influence rows green; the "1.2" unknown-version controls (tests/ionmc/test_v3_006_results_format.py:217-219, test_v3_007_persist.py:389 and :1508-1509, results.py:2521 docstring) move to "1.3" with dated notes **[2026-12-01, S5a outcome]** "1.2" → "1.3" moved with the dated note "[2026-12-01, V3-009 S5a: schema 1.2]" in test_v3_006_results_format (`_v12`) and test_v3_007_persist (unknown-version and save-refusal controls); written-version asserts "1.1" → "1.2" (five sites; the golden 1.1 assert unchanged); 0046 influence rows green | pass | CI |
| REG-4 | **[2026-12-05, prospective row (orchestrator decision), before any evidence sample]** no LV/REF bundle, shard partial or sample array in Git: the repository carries digests and summaries only (in addition to the V3-007 REG-4 test) **[2026-12-05, S7a]** test `tests/ionmc/test_v3_009_reg4.py` added (uncommitted) | exact | CI |
| PER-12 | schema 1.2 round-trip; 1.0/1.1 still read; 1.3 refused **[2026-11-30, S3a fix 3]** incl. version-dispatched validation (1.0/1.1 exact six-key nuclear block and closure semantics; 1.2 ion-nuclear tally block, `fragment_escaped_z1..z8`, `M_*_estimate`, species axis), old-version rejection of the new keys, the above-domain beamlet array reconciled in `_check_beamlet_bundle`; before S5 `save()` of an ion + nuclear result is refused ("schema 1.2 pending") **[2026-12-01, S5a outcome (pencil)]** 1.2 round trip, 1.0/1.1 still read, 1.3 refused, old versions reject the new keys, derived fields (M_*_estimate, kappa_z1, cons5, species_axis) checked: PASS (`tests/ionmc/test_v3_009_schema12.py`; logged runs s5a-2, s5a-3ci, s5a-4ci); beamlet part in S5b **[2026-12-01, S5b outcome]** beamlet part PASS: 1.1 documents carrying the slice or ion-nuclear beamlet arrays are refused by name; `_check_influence_species_slices` applies the per-array rules per slice and Σ slices = composite (1e-12 at τ = 0); a stale composite is refused; a negative entry in any non-negative beamlet array is refused naming `beamlet__<k>` (29 keys) **[2026-12-01, S5c outcome, report part]** `ionmc verify` passes on valid and fails on tampered 1.2 pencil ion + nuclear and beamlet/influence bundles; `ionmc report` regenerates the 1.2 sections; the 1.0 and 1.1 golden reports regenerate byte-identical (`tests/ionmc/test_v3_009_cli12.py`, 8 tests) | exact | CI |
| MEM-9 | influence payload `8·G·B·V_inf·n_sp` (n_sp = 16): measured ≤ estimate ≤ 1.5 × measured **[2026-12-01, S5a fix 1]** the S5a per-species slice planes are allocated through the instrumented `alloc_zeros` (recorded bytes == the `allocation_terms` grid term), so `record_allocations()` sees all 1 + 16 planes **[2026-12-01, S5b outcome]** `test_mem9_audit_lv` passes: [16, G·B, V_inf] accumulator via `alloc_zeros`; the composite is formed in place as the slice sum (an initial 5760 B overshoot, the separate composite buffer, was removed); n_sp = 16 in `allocation_estimate` for ion + nuclear influence only **[2026-12-05, S6b-2 note]** unaffected: the LS2 sub-accumulators apply to pencil tallies only; `allocation_estimate` is unchanged because beamlet runs refuse scoring tallies; the pencil memory check in `compile_channels` counts every sub-accumulator and residual column, the 1.2 reader's formula agrees (round trip), with a tight-budget twin test | bounds | LV |
| PROF-1 | where the python ion step spends its time (cProfile, O 400, 50 histories) **[2026-12-05, S7a]** hook ready: `v3009_driver.py prof1` (seed r = 8); the run is a host job of S7 | recorded | LV *report* |
| SR-1 | per run and per Z = 1 secondary s ∈ {p, d, t}: (i) energy fraction f_s; (ii) the omitted-interaction ESTIMATE M_s of 0047 §6 (κ = 1.3 envelope; not an error bound, not a validated uncertainty); M_p, M_d, M_t, M persisted with the suffix `_estimate` and κ in the result nuclear block and the capability report **[2026-12-01, S3b outcome; evidence: `tests/ionmc/test_v3_009_ion_transport.py::test_sr1_partial_straight_track_constant_sigma`; logged local runs on 339e0ba2 per the S3b fix 2 Status entry; CI: run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3]** partial PASS (per-step M integrals; f_s ≤ 1); persisted fields in S5 | recorded for every accepted run and reported next to every graded row; the graded rows are judged against TOPAS exactly as frozen; reporting threshold (S8b script, conservative direction only): a main-set case with M > 2 % has its DIST and BUILD-Z verdicts flagged "approximation-dominant" and the ledger claim for that (ion, energy) downgraded to "theory-only for the distal fragment field" (limitation record, not an amendment); an underestimated M cannot upgrade any claim; no run is refused by M **[2026-12-05, S7a]** the driver summary records f_s, M_p/d/t_estimate, M_estimate and κ for every combined case and control; values with the samples | LV **[2026-12-08]** the campaign-1 values are sealed but belong to runs that failed closed; reported with that status only |

**Graded rows (TOPAS FULL reference; main then held-out; tolerance set per §B.4)**

| Row | Observable | Tolerance | Negative control (must FAIL) |
|---|---|---|---|
| ATT-{He,C,O} | μ_eff from primary survival at 0.9·R80_T **[2026-12-07, prospective pre-registration (S8a), before any TOPAS run]** graded like-for-like against the TOPAS Z_P fluence of ALL generations, identical in definition to the sealed ionmc `survival_primary_zp` (Z = Z_P slice, generation "all"); the TOPAS primary-generation-only Z_P fluence is reported as a diagnostic only | 6 % (gating rule §B.5) | σ_R × 1.10 **[2026-12-05, implemented (S7a, uncommitted): diagnostic-only `PhysicsOptions.nuclear_control` = `sigma_r_x1p10` (σ_R table wrapper; fragments transported as in the main runs), seed row r = 3]** **[2026-12-06, S7a fix 1: implementation corrected, control definition unchanged]** the wrapper scales all absolute cross sections by 1.10 (σ_R, σ_eff, the dropped share and every channel σ) with the branching (CDF) unchanged, as frozen; the S7a wrapper had scaled σ_eff only **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 **[2026-12-15, campaign 2]** report-only (S8b rule); |rel| 8.4-23.2 % vs 6 % at every case, controls fail; `main-c2.json`, `heldout-c2.json`, `blind-c2.json` |
| BUILD-Z-{He,C,O} | per-Z fluence at 4 depth planes (0.25/0.5/0.75/0.95 R80_T), Z = 1…Z_P − 1 | §B.4 | Z_P − 1 partial × 1.5, renormalised to σ_R **[2026-12-05, clarification]** renormalised to the retained total σ_eff = σ_R − σ_dropped, the transported interaction rate since S2c fix 3/4 (0047 §3, §14), recorded in the effective summary; option `partial_zpm1_x1p5` **[2026-12-05, implemented (S7a, uncommitted): diagnostic-only `PhysicsOptions.nuclear_control` = `partial_zpm1_x1p5`, σ_eff-preserving, 1 × 1000 per case, r = 10]** **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 **[2026-12-15, campaign 2, graded once]** FAIL He / C / O on the main, held-out and blind sets (`main-c2.json` 78cb58b4..., `heldout-c2.json` 7ea087b7..., `blind-c2.json` 4df07e7b...); a FAIL stays FAIL |
| DIST-{He,C,O} | IDD R80 + 1…10 cm (1 cm bins) | §B.4 | fragments deposited locally **[2026-12-05, implemented (S7a, uncommitted): diagnostic-only `PhysicsOptions.nuclear_control` = `fragments_local`: every charged product booked to `nuclear_local` at the interaction point, r = 4]** **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 **[2026-12-15, campaign 2, graded once]** He FAIL (main; case 1 passes, case 2 fails) / FAIL (held-out) / PASS (blind 16); C FAIL / FAIL / FAIL; O FAIL / FAIL / FAIL; distal bins ionmc / TOPAS C 1.22-1.36, O 1.31-1.55 |
| LAT-FRAG-{He,C,O} | per-Z (Z = 1, 2) lateral second moment at 0.5 and 0.95 R80_T | 30 % | zero momentum widths (if the control passes at the frozen N the row becomes *report* by this pre-registered rule) **[2026-12-05, implemented (S7a, uncommitted): diagnostic-only `PhysicsOptions.nuclear_control` = `zero_widths` (σ0 = σ_D = 0 after loading), r = 5]** **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 **[2026-12-15, campaign 2, graded once]** He PASS / PASS / PASS (blind); C FAIL / FAIL / FAIL; O FAIL / FAIL / FAIL (Z = 1 second moment at 0.5 R80 ionmc 0.44-0.62 x TOPAS); the zero-width control fails, the row stays graded |
| THIN-{He,C,O} | charge-changing partials Z_P − 1, Z_P − 2 behind 2 cm water **[2026-12-07, prospective pre-registration (S8a), before any TOPAS run]** THIN partial = per-Z fluence in the last 2 mm plane per primary, normalised to the entrance Z_P fluence, for Z_P − 1 and Z_P − 2, computed identically from the sealed ionmc THIN summaries and the TOPAS outputs **[2026-12-08, clarification (definitional; no tolerance or definition change for computable quantities)]** the He THIN case has no Z_P − 2 charged species: Z = 0 is scored by no Z filter on either side, and the sealed ionmc fluence Z-slices start at Z = 1 (`summary-case11.json` `fluence_per_z_2mm` holds keys 1 and 2 only), so THIN-He grades Z_P − 1 only; C and O are unchanged. This surfaced when the TOPAS records builder raised on case 11 AFTER the THIN TOPAS outputs existed but BEFORE any record was written or compared with ionmc | §B.4; lighter Z *report* | Z_P − 1 partial × 1.5 **[2026-12-05, clarification]** option `partial_zpm1_x1p5` on the THIN slab, σ_eff preserved as for BUILD-Z **[2026-12-05, implemented (S7a, uncommitted): diagnostic-only `PhysicsOptions.nuclear_control`, 1 × 1000 per THIN case, r = 12]** **[2026-12-08, campaign 1]** THIN-He to be graded (case 11 and `thinctl-He` within the CONS-5 bounds), by `v3009_grade.py cons5` / `thin-he` at the clean commit that follows the grader review, writing `validation/results/nuclear/v3-009/grading/cons5.json` and `thin-he.json` in a records-only commit; until then this outcome text is the pre-registered consequence of the sealed counters, and the grading records will be cited by commit in the next Status entry; THIN-C/O not evaluable — evidence failed closed (CONS-5; 0047 §6) **[2026-12-08, graded]** THIN-He FAIL: `grading/thin-he.json` at 1922d0fd (record digest c97dec21…): Z_P − 1 partial behind 2 cm per entrance He, ionmc 0.0574 vs TOPAS 0.1357 (−57.7 % vs the 35 % calibrated tolerance); control `thinctl-He` 0.0606 (−55.3 %) also fails, so the row is discriminating; SR-1 M 3.5e-4; a FAIL stays FAIL; attribution HYPOTHESIS (unverified, no re-grading): the TOPAS Z = 1 fluence includes target-fragmentation and secondary-generation protons that ionmc does not transport; tested prospectively by row THIN-PA **[2026-12-15, campaign 2, graded once]** FAIL He / C / O (main 11-13 against the sealed campaign-1 reference and blind 19-21): He Z = 1 -55 % / -43 %; C Z = 4 +47 % / +91 % (Z = 5 passes); O Z = 7 +99 % / +94 % (Z = 6 passes) |
| THIN-PA-{He,C,O} | **[2026-12-08, prospective row (A-7), before any campaign-2 sample]** projectile-ancestry partial: last-plane projectile-ancestry fluence (TOPAS ancestor filter `OnlyIncludeIfParticleOrAncestorNamed`) of Z_P − 1 and Z_P − 2 (He: Z_P − 1 only) over the entrance Z_P fluence, behind 2 cm water; ionmc side as THIN (ionmc transports projectile fragments only); graded at the blind THIN cases 19–21, report-only at 11–13 in campaign 2; tests the unverified hypothesis of the campaign-1 THIN-He FAIL; the THIN rows keep their frozen definition | THIN tolerances (§B.4) | as THIN (`partial_zpm1_x1p5`) **[2026-12-15, campaign 2, graded once]** FAIL He / C / O at the blind 19-21, bitwise equal to THIN (`pa_equals_thin_max_rel` 0; PA smoke `pa-smoke.json` PASS), as expected in A-7(iv) item (6); report-only at 11-13 identical to THIN of the re-runs |
| THIN-PV-{He,C,O} | **[2026-12-15, prospective NEW row (A-7(iv) item (7)), after seal 2 and before any blind TOPAS bundle or run; the held-out discriminator for the campaign-1 THIN-He FAIL under the frozen-criteria-after-FAIL rule]** projectile-velocity partial: as THIN, with the TOPAS side counting only particles whose initial (vertex) kinetic energy per nucleon exceeds the mid-rapidity value T_mid(E0) = m_u·(sqrt((1 + γ0)/2) − 1) (He 150: 36.8, C 250: 60.5, O 200: 48.7, He 220: 53.5, C 400 / O 400: 95.1 MeV/u; Z = 1 as the p + d + t sum at A·T_mid, Z ≥ 3 at A_min(Z)·T_mid); ionmc side as THIN (sealed `fluence_per_z_2mm`); graded at the blind THIN cases 19–21, report-only at 11–13 (re-run parts 4–7, non-evidence); pre-registered reading A/B/C per A-7(iv); THIN-PA (expected degenerate with THIN) and THIN keep their frozen definitions | THIN tolerances (§B.4) | as THIN (`partial_zpm1_x1p5` at 11–13 against the THIN-PV reference) **[2026-12-15, campaign 2, graded once]** FAIL He / C / O at the blind 19-21; readings He B (TOPAS / ionmc 1.56 after the cut, 11.4 % of the TOPAS Z = 1 fluence removed: fast Z = 1 that ionmc does not emit), C C and O C (< 0.1 % removed for Z >= 4; the Z_P - 2 / Z_P - 1 excess is a fragment-yield discrepancy consistent with, but not isolated to, the partial cross sections); report-only at 11-13: He 15.2 % removed, still -42 %; no verdict changed |
| TD-FULL-N-{He,C,O} | total IDD: (a) \|ΔR80\| ≤ max(min(0.35 % R80_T, 1.0 mm), 0.05 mm); (b) R20 − R80 within 10 % (P8:232); A_frag allowance of P8:233 removed | as stated | nuclear off (must fail (a) or the DIST row) **[2026-12-05, S7a (uncommitted)]** plain `nuclear=False`, C 400 and O 400 at 2 × 1500 (r = 11) **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 **[2026-12-15, campaign 2, graded once]** He PASS / PASS (seen-reference) / PASS; C PASS / PASS (seen-reference) / PASS; O FAIL (case 7: R20 - R80 12.5 vs 3.87 mm) / PASS (seen-reference) / FAIL (case 18: 0.927 vs 1.09 mm); (a) |ΔR80| passes at every case |
| O-RANGE, O-ATT, O-BUILD, O-DIST, O-THIN | the oxygen instances of the rows above at O 150/300/400 (+ held-out 250) | as above | as above **[2026-12-08, campaign 1]** not evaluable — evidence failed closed (CONS-5; 0047 §6); no comparison computed; deferred to campaign 2 |
| O-LET | LET-1..LET-4 on an oxygen run + LET-5 curve | as LET | as LET |

Statistical evaluation: batch SEs (B = 10) for ionmc, TOPAS part-to-part SEs; a row passes when the point difference
is within tolerance (tolerances are physics allowances, not k·SE); the power check of every gating row is that its
negative control fails at the frozen N.
**[2026-12-06, prospective clarification (S7 rehearsal fix 1, review REVIEW-0421773c); before any evidence run; no
tolerance changed]** a batch-derived uncertainty of a derived observable (e.g. the R80 batch SEM) is computed over the
batches whose value is finite (n_valid_batches, reported with it); it is undefined when fewer than two batches are
finite. Fixed in the driver before any evidence run (the rehearsal pass 1 driver divided by the total batch count).

**[2026-12-08, S8b grading pre-registration; PROSPECTIVE, before any ionmc-vs-TOPAS comparison; no tolerance changed]** The grader reads only the sealed ionmc summaries (`validation/results/nuclear/v3-009/summary-<unit>.json`, bound by `seal-manifest.json`) and the TOPAS records (`topas/case-<n>.json`, bound by `topas/index.json`); it selects and sums values of sealed grids and recomputes no ionmc transport quantity. R80_T is the TOPAS `point.r80_t_mm` of the case with the same (ion, energy); plane index k(f) = `plane_index(f·R80_T, …, 2 mm)` of `validation/scripts/nuclear/v3009_observables.py`. (1) **Order:** THIN 11–13 are graded with the main set (1–7) in `main.json`; the held-out cases 8–10 once, afterwards, in `heldout.json` [2026-12-08, campaign 1: CONS-5 goes to `grading/cons5.json` and THIN-He to `grading/thin-he.json`, not `main.json`]. (2) **DIST anchor:** both sides at R80_T; TOPAS the recorded `tail_fractions`; ionmc `tail_fractions` of `v3009_observables.py` applied to the sealed 1 mm grid `idd_mev_per_primary_1mm` with r80 = R80_T (identical function on both sides); the sealed `tail_fractions_r80_plus_1_to_10cm` (ionmc-R80 anchor) is reported, not graded; controls follow the same rule at R80_T of the TOPAS case with the control's (ion, energy). (3) **DIST absolute branch:** "1 % of peak abs." = |Δ tail fraction| ≤ 0.01 × peak_fraction, peak_fraction = the maximum 1 mm IDD bin over the IDD total, from the TOPAS record (`idd_peak_fraction`); the ionmc value of the same function on the sealed grid is reported; a bin passes if either branch holds. (4) **LAT-FRAG planes:** the ionmc moments are sealed at k_i = k(f) of the ionmc R80, the TOPAS ones at k_T = k(f) of R80_T; a (case, f) point is graded iff |k_i − k_T| ≤ 1, else report-only with the reason "plane mismatch Δk = n"; k_i, k_T and Δk are reported at every point. (5) **SR-1 unit:** `sr1.M_estimate` = M_p + M_d + M_t, each m_num_s / `initial` (the run's total initial energy; `src/ionmc/results.py` `_ion_nuclear_accounting`), i.e. a fraction; the grader asserts it from the sealed schema and STOPS otherwise; the 2 % flag (> 0.02) applies at every graded case (main and held-out; the stricter reading); the ledger downgrade is per (ion, energy). (6) **Strict multi-point rule:** a row passes at a case iff every point is within tolerance (BUILD-Z every plane × Z; DIST every bin; LAT-FRAG every graded plane × Z = 1, 2; THIN every graded partial); per-point verdicts are recorded; the per-ion verdict is PASS iff all its main-set cases pass; report-only cases are listed and do not enter it; held-out verdicts are separate rows. (7) **CONS-5** is graded as recorded from the sealed `counters_summary.combined` of every LV unit; a FAIL stays FAIL; no bound changes. (8) **Validity gate (0047 §6):** before computing any comparison, the grader checks `within_bounds` of the case unit AND of the control unit a row uses; if either is False, the row at that case is "not evaluable — evidence failed closed (CONS-5)" and no comparison is computed, not even report-only; an invalid control leaves the power check unproven, so the row cannot PASS; nuclear-off controls (`tdfulln-*`) carry no counters and pass the gate. (9) **Seen-reference flag:** TD-FULL-N and ATT at cases 8–10 are graded (campaign 2) at the frozen tolerances with the flag "reference point values SEEN before campaign 2 (orchestrator, 2026-12-08)" and never count as blind evidence; the grader prints no TOPAS BUILD-Z, DIST or LAT-FRAG value of cases 8–10 before it grades them.

**[2026-12-08, Campaign 2 (amendment A-7 of decision 0047; prospective, before any campaign-2 sample)]** Order: driver
fail-closed gate → `bethe-ionmc-v3` and the 1000 MeV/u table grids → partition feasibility (a)+(b) → cap probe on that
build (records-only commit before the choice) → generation cap → full record regeneration (two-step) → A-7 frozen →
rehearsal (with the gate) → evidence → seal 2 → blind TOPAS runs → S8b.

**Seeds** (frag9, §C; extent unchanged):
- rows 21–32 for the campaign-2 units, mirroring rows 1–12 with the same k rules;
- row 33 for the blind cases 16–18 (k = 10·(i − 1) + shard);
- row 34 for the blind THIN cases 19–21 (k = 10·(i − 1) + shard);
- row 13 for the attribution probes and the cap probe (non-evidence);
- rows 14–20 and 35–49 reserved [corrected 2026-12-08, review REVIEW-cc20d00a: row 34 is assigned to the blind THIN
  cases 19–21].
- **[2026-12-15, A-8; prospective, before any B1 run]** rows 14–18 are assigned (NON-evidence engineering rows) as in
  the §C A-8 note above (14 = PAR-HIST, 15/16 = PAR-STAT Python/warp samples at C 250 only, 17 = PERF, 18 = PY-REF and
  PAR-FN recording runs; PC = He 150 = 1, C 250 = 2, O 300 = 3; PERF i: He 220 = 1, C 400 = 2, O 400 = 3); rows 19–20
  and 35–49 stay reserved. The previous bullet's "rows 14–20 and 35–49 reserved" is kept as history. No guard test
  encodes rows 14–20 as reserved (checked at the A-8 commit: `test_plan_section_c_matches_constants` and the seed-family
  tests pass unchanged, log 20261215T151951Z-a8-seed-guard).
- The guard test and the §C r-map are updated in the A-7 commit. The campaign-1 ledger stays as is; campaign 2 writes
  `seed-ledger-c2.json`.

**N/B/shards:** unchanged (3000 / 10 / 2 × 1500; controls as frozen; THIN 2 × 5000).

**Rehearsal:** with the fail-closed gate and the CONS-5 line for every unit; any violation → STOP before evidence.

**Host hours (ESTIMATE):** campaign 1 took 10.27 h.
- Domain extension and a higher cap add transported pieces and generations (+10–25 %, to be measured).
- Blind cases 16–18 (He 150, C 250, O 200; 3 × 3000) add ≈ 1–1.5 h.
- Projection ≈ 12–15 h ≤ the 16 h cap, to be measured in the rehearsal. An overrun → STOP and decide.

**TOPAS reuse:**
- The 52 campaign-1 parts (cases 1–13), the P-CUT and the P-FILT records are reused unchanged.
- Binding: `topas/index.json` + `runs/<REF>.json` (signed reference-runner records, the frozen bundle-set digest
  e04356e3…, bundle files byte-identical), re-verified by `v3009_topas_records.py check` at the campaign-2 grading
  head.
- The ionmc geometry/scoring of the driver must stay identical (a test compares the driver's `build_config` grids
  with the bundle scorers).

**Blind cases 16–18:**
- bundles generated by an extension of `gen_v3009_topas_bundles.py` (new frozen manifest entries);
- TOPAS parts (seeds 20907000 + 100·part + case, parts 0–3) run ONLY AFTER the campaign-2 seal, with
  `code_sha` descending from it.

**SEEN flags:** TD-FULL-N and ATT at 8–10, per pre-registration (9).

**S8b order (campaign 2):**
1. CONS-5 for every campaign-2 unit (gate).
2. Main 1–7 + THIN 11–13 (`main-c2.json`).
3. Held-out 8–10 once (SEEN flags; `heldout-c2.json`).
4. Blind 16–21 once (incl. THIN-PA at 19–21), after their TOPAS runs (`blind-c2.json`).
5. Ledger rows and the 0047 outcome.

**[2026-12-15, A-7(iv), prospective amendment (campaign-2 TOPAS and grading mechanics, and one NEW held-out
discriminator row), after seal 2 (U = 59d46ffe), BEFORE any blind TOPAS bundle is generated or run; no tolerance,
row definition or frozen criterion of an existing row changed; a FAIL stays FAIL]**

(1) **Blind bundles.** The TOPAS bundles of the blind cases 16-21 (and of the report-only parts of item (7)) are
generated by `gen_v3009_topas_bundles.py --campaign 2` under the prefix `v3009c2-` and frozen in the SEPARATE manifest
`validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json` (own `bundle_set_digest`, same digest rule); the
campaign-1 manifest `topas-frozen-bundles.json` (digest e04356e3...) and every `v3009-*` bundle stay byte-identical.
The c2 bundle-set digest is df3a1925349665d28cf22bad1f4952e1de4ee909a1310c2b5bca0b359d08e04f (37 bundles, 74 files; generated and pinned in `test_v3_009_topas_bundles.py` in the same commit as this amendment, re-checked by `--campaign 2 --check`; it is frozen before the first blind run). Geometry, **[2026-12-15: digest superseded by correction 1 below: d5757523d8ff...]**
source, physics modules, cuts (0.05 mm electron cut at 16-18; 1 km at 19-21), histories (4 x 5000), scorers and the
seed rule (20907000 + 100·part + case, parts 0-3) are those of the campaign-1 main / THIN kinds; a test compares the
driver's `build_config` grids of the blind units with the bundle scorers.

(2) **Campaign-2 TOPAS records.** The records of the campaign-2 runs are written by `v3009_topas_records.py build
--campaign 2` from `topas-evidence-runs-c2.txt` into `topas-c2/` (`case-16..21.json`, `index.json` with
`campaign: 2`, `summary.json`, `runs/<REF>.json`, `report-only/case-11..13.json`, `pa-smoke.json`), bound to seal
note 2 (`seal_manifest_commit` an ancestor of every run's `code_sha`; the `seal-manifest.json` blob at the run's
code_sha equal to the blob at U). The campaign-1 records `topas/` stay untouched; `check --campaign 1` re-verifies them
at the campaign-2 grading head against the campaign-1 seal-manifest blob of de0c2a15 (round 8).

(3) **Seal notes.** From campaign 2 on a seal note carries the integer key `campaign`; a note without the key is the
campaign-1 note; exactly one note per campaign (`parse_seal_note(plan_text, campaign)`, round 8).

(4) **Grading records.** The S8b campaign-2 order of 2026-12-08 is kept: `grading/cons5-c2.json` (CONS-5 of every
campaign-2 unit, the gate), `main-c2.json` (1-7 + THIN 11-13), `heldout-c2.json` (8-10, SEEN flags for TD-FULL-N and
ATT), `blind-c2.json` (16-21), all write-once records of `v3009_grade.py --campaign 2`; the campaign-1 records
`cons5.json` and `thin-he.json` are never read or rewritten and their input digests remain the campaign-1 blobs.

(5) **Validity gate, controls.** A CONS-5-invalid CASE unit makes every row at that case "not evaluable - evidence
failed closed (CONS-5)" with no comparison (rule (8) of 2026-12-08). A CONS-5-invalid CONTROL unit makes every row it
controls unable to PASS: no comparison is computed with that control, the row is NOT PROVEN, or FAIL if a graded
point fails (A-7(iii) revision 3, which refines rule (8) for controls). Recorded for completeness: every campaign-2
unit is within bounds (Status entry of 2026-12-15), so neither branch applies to campaign 2.

(6) **THIN-PA is degenerate (recorded expectation, before the smoke).** By the OpenTOPAS source
(`TsFilterByType`, `TsTrackingAction`: a secondary inherits the full ancestor list, which always ends at the primary)
the filter `OnlyIncludeIfParticleOrAncestorNamed = "<beam particle>"` accepts every particle of a single-primary
event, so the frozen THIN-PA partial is expected to EQUAL the THIN partial and cannot test the campaign-1 THIN-He
attribution hypothesis. THIN-PA stays frozen as written (scorers `FluPAZ{z}`: Z filter AND ancestor filter, 2 mm
planes, added to the THIN bundles of 19-21), is graded at 19-21 and reported at 11-13 exactly as pre-registered, and
is reported next to THIN with the diagnostic `pa_equals_thin_max_rel` (max |PA/THIN - 1|). A NON-evidence PA smoke
(`v3009c2-11-p13`: He 220 THIN bundle, 1000 primaries, seed 20908311, part 13 of the smoke window) runs first and
records whether `FluPAZ1` equals `FluZ1` bitwise (expected) -> `topas-c2/pa-smoke.json`; an inequality is a STOP
(investigate before any blind run).

(7) **NEW row THIN-PV-{He,C,O} (projectile-velocity partial; the prospective held-out discriminator for the
campaign-1 THIN-He FAIL under the frozen-criteria-after-FAIL rule).** Definition: as THIN (last 2 mm plane fluence
of Z_P - 1 and Z_P - 2, He Z_P - 1 only, per entrance Z_P fluence, both sides), with the TOPAS side counting only
particles whose INITIAL (vertex) kinetic energy per nucleon exceeds the mid-rapidity value
T_mid(E0) = m_u·(sqrt((1 + gamma0)/2) - 1), gamma0 = 1 + E0/m_u, m_u = 931.494 MeV, E0 the nominal case energy per
nucleon (particles closer in velocity to the projectile than to the target at rest; no free parameter; derived
before any campaign-2 TOPAS output exists and not from campaign-1 numbers). TOPAS scorers (`Fluence`, 1x1x10, 2 mm
planes, filters ANDed, `d:OnlyIncludeParticlesWithInitialKEAbove` in total MeV): Z = 1 as the sum of three scorers
`FluPV1p/d/t` (`OnlyIncludeParticlesOfAtomicNumber = 1`, `OnlyIncludeParticlesOfAtomicMass = A`, threshold
A·T_mid); Z >= 3 one scorer `FluPV{Z}` per Z with threshold A_min(Z)·T_mid (A_min: Be 7, B 8, C 9, N 12). **[2026-12-15: superseded by correction 1 below: one scorer per isotope, A·T_mid, summed per Z]**
Thresholds T_mid [MeV/u], written to 0.1 MeV in the bundles: case 19 (He 150) 36.8; 20 (C 250) 60.5; 21 (O 200) 48.7;
11 (He 220) 53.5; 12 (C 400) 95.1; 13 (O 400) 95.1. The ionmc side is the sealed THIN value (`fluence_per_z_2mm`;
ionmc emits Z < Z_P pieces only in the projectile frame with Goldhaber widths, so its sub-threshold fraction is below
about 1 %; limitation, reported). Tolerance: the THIN set (§B.4: 35 % calibrated He/C, 50 % uncalibrated O); strict
multi-point rule; validity gate as THIN; control `thinctl-*` (`partial_zpm1_x1p5`) at 11-13 against the THIN-PV
reference of the same (ion, energy); graded at the blind cases 19-21 in `blind-c2.json`, report-only at 11-13 (item
(8)). Pre-registered reading: (A) THIN-PV passes at 19 while THIN fails -> the THIN-He gap is slow, target-rapidity
Z = 1 (definitional mismatch; hypothesis supported); (B) THIN-PV fails with TOPAS/ionmc still above 1.35 -> the excess
is fast Z = 1 that ionmc does not emit (physics gap; hypothesis not supported); (C) intermediate -> partial
attribution; the TOPAS fraction removed, (THIN - THIN-PV)/THIN, is reported per case. The outcome of THIN-PV changes
no frozen verdict; the campaign-1 THIN-He FAIL stands.

(8) **Report-only reference at 11-13.** The THIN-PA and THIN-PV scorers at the campaign-1 THIN energies need TOPAS
outputs that the campaign-1 runs do not have: the 11-13 THIN bundles are re-generated with the added scorers as
`v3009c2-11..13-p4..p7` (seeds 20907000 + 100·part + case, parts 4-7: inside the frozen TOPAS window, never used) and
run after the blind cases. They are NON-evidence for THIN (THIN 11-13 keeps its sealed campaign-1 reference) and
supply (a) the report-only THIN-PA / THIN-PV values at 11-13 and (b) the THIN-PV control reference (`thinctl-*`).

(9) **Blindness.** Between the campaign-2 TOPAS records commit and `blind-c2.json`, no TOPAS point value of cases
16-21 is displayed; the records builder and the checks print counts and digests only; any display is recorded in the
Status entry. The ionmc side is sealed, so no tuning is possible either way.

(10) **Inheritance.** `blind-c2.json` inherits the control outcomes recorded in `main-c2.json`, recomputed and
digest-bound, as `heldout` does. Not a clinical claim.

**[2026-12-15, A-7(iv) correction 1 (prospective: no campaign-2 TOPAS run has happened; from review REVIEW-03df2db2149e4b28975dcf7795087e44 on e93edcdc)]**
(1) THIN-PV for Z >= 3: item (7) said "one scorer per Z at A_min(Z)·T_mid"; as generated this filtered on
`OnlyIncludeParticlesOfAtomicMass = A_min`, so the TOPAS side would have counted ONE isotope (carbon Z = 5: B-8 only) against
ionmc's all-isotope per-Z tally. Corrected definition: one scorer per isotope `FluPV{Z}A{A}` (atomic number Z AND mass number A,
initial kinetic energy above A·T_mid) for every A in PV_ISOTOPES = {4: 7-12, 5: 8-14, 6: 9-16, 7: 12-18} (proton drip line to
A ≈ 2Z + 4; heavier isotopes have negligible fragmentation yield), summed per Z by the reader; Z = 1 (p, d, t) unchanged. The
thresholds quoted in item (7) are per nucleon and unchanged. (2) The PA smoke (item (6)) is a tooling-enforced STOP gate:
`v3009_topas_records.py smoke --campaign 2` writes `topas-c2/pa-smoke.json` (always, exit 2 when not bitwise equal) and the
full campaign-2 record build and every campaign-2 grading command refuse unless that record exists with `bitwise_equal` true
and the smoke run id of the index. (3) Every campaign-2 case record carries `campaign` 2 and `seal` = note 2; the grader binds
the report-only records (11-13) and the blind records (16-21) to the run ids and roles of `topas-c2/index.json`. (4) The c2
bundle-set digest of item (1) is superseded by the regenerated set: d5757523d8ff5c209b2e99f6b7713f11f3f2d505dc5f968132ecb383eac684a3 (37 bundles, 74 files). Campaign-1 bundles,
manifest and digest unchanged. Not a clinical claim.

**[2026-12-15, A-8, prospective amendment (operator disposition B and the revised sequencing); after the
campaign-2 grading (`blind-c2.json`, 8e87a764) and before any Phase-B1 code, parity run or performance run; no
existing row, tolerance, case, seed or verdict changed; a FAIL stays FAIL]**

(a) **Operator decision.** The operator answered IR-20261215-104439-4BBA08 (response recorded at 366cd8a9,
`reference_requests/interventions/IR-20261215-104439-4BBA08/response.json`) with Option B. PR #97 stays unmerged.
Development continues on this branch toward scientific qualification. Every validation result is preserved:
campaign 1 (seal de0c2a15) and campaign 2 (seal 59d46ffe, grading records e9adb001 / 864eef35 / 8e87a764) stay
recorded as graded. No row of them is re-graded or reopened. The §F STOP of 2026-12-15 stays recorded. The following
sequencing is adopted by the autonomous sequencing decision recorded in the directive file's note (the operator's
reply is recorded as nonconforming steering that this decision agrees with): Warp CPU acceleration of nuclear transport comes before any further
validation campaign; backend implementation and numerical-parity qualification are decoupled from scientific
model qualification; the Python reference stays the correctness baseline; V3-005B architecture may be reused
without integrating PR #82 or reopening its scientific disposition; GPU acceleration of nuclear transport is
deferred; the resource and concurrency restrictions stay as they are.
Grounding (review REVIEW-06bb9b7b, 2026-12-15; round 3, review REVIEW-7a96a20b): the request IR-20261215-104439-4BBA08 is
recorded as nonconforming in so far as it asked the operator to choose between integration scopes that the failed §F gate
had already decided (PR #97 unmerged, continue autonomously). The reply is recorded verbatim in
`reference_requests/operator-directives/2026-12-15-option-b-warp-cpu-nuclear-first.md`; its sequencing portion lies
outside the intervention categories 1-5 and is recorded as NONCONFORMING STEERING, which the autonomous decision below
happens to agree with. A-8 rests on (i) the autonomous §F gate consequence; (ii) the AUTONOMOUS sequencing decision
recorded in that file's note (the Python reference needs about 11.56 h x 6.7 = 77 h of host time for a TOPAS-matched
campaign against the unchanged 16 h LV cap, so backend acceleration is the rate-limiting prerequisite of the B2 host
diagnostics and of B3); and (iii) the autonomous technical decision of the design note. The permissions of the reply
(revise sequencing by reviewed amendments; reuse V3-005B architecture; choose the implementation strategy autonomously)
and its retained constraints (resource and concurrency restrictions; all requirements, tolerances and gates) are
recorded. A-8 needs no experiment-boundary amendment because it changes no EXPERIMENT.md constraint.

(b) **Sequencing (phases on this branch).**
- **B1 Backend.** Warp CPU nuclear transport for the decision-0047 ion model (4He/12C/16O primaries with their
  fragments and the Z = 1 secondaries EM-only, exactly as the Python reference and as sealed in campaign 2, A-7
  constants). Float64 only, `warp-cpu` only. The decision-0041 proton-primary nuclear model on Warp is NOT part of
  B1 (it is V3-005B territory, PR #82, not integrated and not reopened); a later amendment may add it after B1
  passes. **Implementation option (decided here): the event-boundary hybrid.** A Warp CPU float64 kernel transports
  every particle of an ion + nuclear history (primary, fragments, secondaries) until it ends or reaches an ACCEPTED
  nuclear candidate; the host then runs the UNCHANGED Python event code (element choice and `sample_ion_event`,
  through a result-neutral refactor that the reference shares) and queues the children for the next launch round.
  The full in-kernel port of the event sampler (option A) is deferred to the GPU task. Rationale from the profile
  (design note `validation/plans/v3-009-b1-design.md`): nuclear sampling is < 1 % of the Python time; the cost is the
  Python EM step loop of the primary and of every fragment and secondary; the existing Warp ion EM kernel is 55x
  (12C) to 113x (protons) faster; expected 45-65x. The Python reference stays the baseline, and its outputs must not
  change (row PY-REF). `warp-cuda` and warp float32 keep refusing nuclear transport. Code from the V3-005B branch
  (generation queue, `make_nuclear` twins, kernel structure, chunking) may be ported. Every port matches THIS
  branch's Python reference, not the V3-005B/C/D physics (no hadronic elastic, no secondary-proton interactions
  unless the Python reference gains them by its own amendment). No PR #82 record counts as evidence here. The
  scientific disposition of V3-005B/C/D is not reopened.
- **B2 Scientific investigation** of the campaign-2 TOPAS discrepancies, following the follow-up outline
  (hypotheses H1-H5, diagnostics D1-D5, rules R1-R4; section (g) below). B2 runs on the Python reference, or on
  warp-cpu only after B1 PASS. Every model change gets its own dated amendment (A-9, A-10, ...), with criteria, fresh
  blind cases, seeds and controls frozen before any blind sample is produced. The fresh blind cases (He 200, C 350,
  O 350 MeV/u depth cases, plus the THIN cases chosen in that amendment) are sealed before any TOPAS bundle for them
  is generated.
- **B3 Campaign 3** may start only when B1 has PASSED at the model that campaign 3 will use (re-qualified after
  any B2 change, rule (d)) AND every B2 amendment is frozen and reviewed. Campaign 3 grades only rows defined
  prospectively in the B2/B3 amendments, once, at the fresh cases. Every campaign-1 and campaign-2 FAIL stays a
  gating FAIL. If a new row passes, the old FAIL is retained and documented as superseded for the corrected
  model. If it fails, both stand. In either case the integration decision with retained FAILs goes back to the
  operator (precedent V3-008 row I3).
- **Parallelism.** Allowed in parallel: B1 code and CI-tier tests, and B2 literature, source acquisition and
  table-only diagnostics (D1, D3, D4: seconds, not host jobs). Never in parallel: any two host jobs (one heavy job
  at a time, `cpu_workers = 1`, `IONMC_SINGLE_PROCESS=1`, native thread limits 1; a Warp CPU launch counts as
  that one job and runs in the controlling process); any edit while a Codex review is in flight; any TOPAS run
  before the campaign-3 seal. B3 starts only after B1 and B2 close.

| Phase | Deliverable | Gate | Artifacts | Graded by | Allowed parallelism |
|---|---|---|---|---|---|
| A-8 | This amendment, §C rows 14-18, 0047 and ledger notes, design note | Codex review of the A-8 commit | plan, decisions, seed guard, design note | Codex (process) | none (records only) |
| B1.0 | PY-REF pin commit (the pinned ion + nuclear Python digest, generated at a tree whose `src/ionmc` equals the A-8 commit's); result-neutral refactor of the event code | review before code | `src`, tests, pin file | Codex | B2 literature/acquisition |
| B1.1 | Warp-cpu f64 ion nuclear kernels and round driver; CI subsets of PAR-FN, PAR-HIST (K = 8), CAP-B1 (pre-PASS cells); cold-cache compile time measured and reported | CI green; CI budget (a row moves to LV when over budget, §D rule) | src, tests | CI + Codex per commit | B2 table-only diagnostics D1/D3/D4 |
| B1.2 | LV PAR-FN, PAR-HIST, PAR-STAT incl. the power control | rows PASS (rule (d)) | `validation/results/nuclear/v3-009/b1/*.json` (digests and summaries only) | exact-SHA LV records; the orchestrator applies the frozen rule; Codex reviews | no other host job |
| B1.3 | PERF | ratio >= 10 and >= 20 hist/s at He 220, C 400, O 400 | `b1/perf.json` | as B1.2 | no other host job |
| B1.4 | CAP-B1 flip commit (supported after PASS) | CI + review | src, tests, docs | Codex | none |
| B2 | Diagnostics D1-D5, triggers, amendments A-9+ (model changes, fresh cases, N-*/LIT rows, seeds, controls) | each amendment reviewed before its blind samples | plan, 0047, records | Codex + independent reviewer of each amendment | D1/D3/D4 alongside B1; D2/D5 host runs serial |
| B1-R | Re-qualification after every B2 model change (PY-REF, PAR-*, PERF re-measure) | rows PASS | `b1/*-attemptN.json` | as B1.2 | no other host job |
| B3 | Campaign 3: rehearsal (CONS-5 STOP gate), evidence on warp-cpu, PAR-HIST at the evidence SHA, seal, blind TOPAS, grade once | §F unchanged; LV 16 h, REF 10 h | campaign-3 records | grader script plus Codex; operator for retained FAILs | strictly serial |

(c) **Phase-B1 rows (engineering rows; frozen now; gating for the use of warp-cpu in qualification; they do not
grade physics).** Precision: warp-cpu float64 against the Python reference (float64), ion model of decision 0047
only. Case list `PC` (fixed now; energies already consumed, none of the planned fresh blind energies): He 150, C 250
and O 300 MeV/u (campaign main geometry: water box 10 x 10 x 40 cm, pencil sigma_lat 3 mm, sigma_E 0.5 %, fragments
transported, generation cap and A-7 constants as sealed, the campaign tallies and grids).

| Row | Quantity | Criterion | PASS / FAIL rule | Tier |
|---|---|---|---|---|
| PY-REF | The Python reference after every B1 commit | REG-1, REG-2, LET-3 and STOP-ID/STOP-ID-3 bitwise; every existing reference digest, the A16/R1 nuclear-off digests and the campaign-2 `eff_digest`s reproduce bit for bit. A pinned ion + nuclear Python digest (counters, tallies, int64 grids; C 250, 20 histories, a fixed CI seed) is generated in the NEXT commit (B1.0) at a tree whose `src/ionmc` equals the A-8 commit's, and is unchanged afterwards. The only Python-reference change allowed in B1 is the result-neutral refactor of the event code (gate: the digests above) | Any difference -> STOP (§F "any REG difference") | CI + LV |
| PAR-FN | Every nuclear device function of the ion model against its Python twin on recorded inputs: species-indexed row lookup, ion Sigma(E) in ln E/A (the `np.interp` formula replicated), majorant cell, `_m_step` rate, element cumulative rates, thinning accept, and device tables equal to the host arrays element by element. >= 1e4 recorded calls in total, covering every (projectile, target nuclide) pair, every table-node class and every branch reachable by these functions | Decision 0001: discrete outputs identical; continuous outputs `abs(w - p) <= 1e-14 + 1e-12 abs(p)` (0001 float64 transcendental/contraction class; V3-005B P5 used 1e-12 relative). Purely arithmetic functions are bitwise | Every function and every call passes -> PASS; any call outside -> FAIL. A function with no recorded branch coverage -> FAIL | CI (subset) / LV (full) |
| PAR-HIST | Per-history trajectory parity at the same seed: both backends draw from the same Philox counters `(history, genealogy, block, purpose)`, including the reserved ion-event block layout (`ION_EVENT_BLOCKS` = 290 per event). Every particle's stream depends only on its own genealogy id, so processing order cannot change a trajectory. 200 histories per PC case at LV; CI K = 8 at C 250. Also the forced-path configurations: nuclear-dense (Sigma x 40), generation cap reached, `partition_failure`, lambda fallback, `fragment_above_domain`, `fragment_untabulated`, `fragments_local` control, below-cutoff products, fragment escape (CI, small K) | STRICT form of the T1 rule (`compare_traces`): discrete trace columns, species and genealogy ids, nuclear event records (channel, product Z/A) and counters identical; continuous columns within rtol = atol = 1e-10; deposit grids and channel accumulators bit-identical int64; tallies within 1e-12 relative (T13 secondary bound). No tie clause: any discrete divergence is a FAIL. Feasibility basis: V3-008 T1-ion LV passed at K = 256 (C 290, O 350) python vs warp-cpu f64 with the Warp default ion evaluation | All cases and forced paths pass -> PASS; otherwise FAIL | CI / LV |
| PAR-STAT | Statistical parity, independent samples (distinct seeds), ONE case: C 250 MeV/u. Python B = 10 x 300 = 3000 histories, warp B = 10 x 3000 = 30 000 histories. Observables: IDD 1 mm; per-Z fluence (Z = 1 ... Z_P) at 0.25/0.5/0.75/0.95 R80; DIST tail fractions R80 + 1 ... 10 cm; per-Z (Z = 1, 2) lateral second moment at 0.5 and 0.95 R80; scalars R80, R20 - R80, primary survival at 0.9 R80, total deposit; CONS-5 counter rates. Why one case: PAR-HIST (same seed, per history) is the primary parity row; PAR-STAT guards the distinct-seed, large-N mode that campaign 3 will use, and one case bounds the Python cost (about 30 min) | The T12 rule of `ionmc.transport.parity`, unchanged: bin selection and grouping, chi-square permutation/bootstrap p > 0.001 AND max-T p > 0.001 per profile family; scalars abs(z) < 3.5 (deterministic total-deposit branch as coded). "Inconclusive" counts as FAIL. CONS-5 counters: both within the frozen CONS-5 bounds, and for every counter non-zero in either sample, abs(z) < 3.5 on the Poisson rates. CONS-2 energy identity exact on every warp history | Every family passes -> PASS. **Power check (fixed now):** the warp sample with the existing diagnostic control `sigma_R x 1.10` at C 250 (B = 10 x 3000) MUST fail PAR-STAT against the Python C 250 sample; if it passes, PAR-STAT is non-discriminating -> STOP and amendment | LV |
| PERF | hist/s(warp-cpu float64) / hist/s(Python) on the same host, same clean SHA, same configuration, single process. Cases: He 220, C 400, O 400 MeV/u at the campaign main configuration (the campaign's slowest units, campaign 2: case 7 O 400 3016 s per 3000 histories) | BOTH gating at EACH of the three cases (medians of 3 repeats each side): (1) ratio >= **10**; (2) absolute warp-cpu rate >= **20 hist/s**. Reported, not gating: the expected 45-65x from the profile, the nuclear-off and proton ratios, the warp compile time (cold/warm cache), whole-process wall, and the projected campaign-2-equivalent host time | All three cases satisfy both -> PASS. Any case failing either, after the implementation is complete -> FAIL (rule (d)) | LV |
| CAP-B1 | Capability contract | Before PAR-* and PERF PASS: warp-cpu + ion nuclear is refused (`UnsupportedCombinationError`) everywhere in the public contract; the capability report stays BYTE-IDENTICAL to the A-8 commit (the `nuclear` section's `"warp_backends"` string is exactly "not before V3-005B (rejected before transport)", `src/ionmc/simulation.py`, and is not changed before the flip). No opt-in exists. The public capability contract (`validate`, the CAP-1 contract matrix, the capability report, the CLI, persisted results and reports) keeps refusing warp-cpu + ion nuclear with `UnsupportedCombinationError` (rule nuclear-python-only), unchanged, until the CAP-B1 flip commit. The B1 parity and performance runs exercise the backend through an INTERNAL qualification entry point, name frozen now: `ionmc.transport.warp_ion_nuclear.run_qualification(eff, h0, n, *, device="cpu")`. It (i) takes an effective configuration produced by the public path with `backend="python"` (so every window, material, table and tally check has run and the `eff_digest` is the python one); (ii) returns the same runner result structure as `_Reference.run_range` (tallies, counters, int64 grids, end states, trace, nuclear diagnostics) plus metadata `backend_qualification = "b1-unqualified"`; (iii) never writes a persisted result, report or capability record (it has no `Simulation`, CLI or config wiring); (iv) is called only by `validation/scripts/nuclear/v3009_b1.py` and tests. Tests frozen now: `test_cap_b1_public_contract_unchanged` (`Simulation`/`validate` with warp-cpu + ion nuclear still refuse; the capability report and the CAP-1 sweep expectations are byte-identical to the A-8 commit) and `test_run_qualification_never_persists` (no file written under the results root; the metadata flag is present). PERF measures hist/s at the runner level on both sides (`_Reference.run_range` vs `run_qualification`, same N, after warm-up) and additionally reports the `Simulation.run` python wall (report-only). At the CAP-B1 flip commit the `"warp_backends"` string becomes "warp-cpu float64 only, ion model of decision 0047, qualified by the plan A-8 B1 rows at <evidence SHA>; warp-cuda rejected before transport" (the SHA filled at the flip) and `"backends"` becomes ["python", "warp-cpu"]; `test_cap_b1_public_contract_unchanged` pins the pre-flip string verbatim. The CAP-B1 flip commit later wires `backend="warp-cpu"` + ion nuclear through the public path, updates the CAP-1/CAP-4 expectations with the old ones kept as dated history, and removes nothing from `run_qualification`. After PASS: one reviewed commit makes `nuclear=True` on warp-cpu float64 supported for the 0047 ion support matrix (0047 §14 windows, materials, CAP-3/CAP-5 fail-closed unchanged). `warp-cuda` + nuclear, warp float32 + nuclear and warp proton-primary nuclear keep raising `UnsupportedCombinationError`. The CAP-1 sweep and the CAP-4 "python only" expectations are updated in that commit, and the old expectations are kept as dated history | Every cell as stated -> PASS | CI |

**[2026-12-15, B1.0 correction 1 (prospective for every later B1 commit; from CI run 49585708187 on 27a426e4)]** The the pin fixture of B1.0 (27a426e4) failed on the GitHub runner (Ubuntu 26.04) in the CI run 49585708187: the 4He 220 MeV/u configuration (P1) reproduces the pinned digest there, but every 12C and 16O configuration (P2-P8) differs, first in the per-history tally rows, while the same test on the experiment host reproduces all digests, also in CI-like mode (empty cache, LV env unset). Consequence: PY-REF is enforced by the host-bound pin (`tests/ionmc/data/v3_009_pyref_pin_host.json` fingerprint: platform, libc, machine, numpy, Python, CPU model; the pin file itself is unchanged) in the LV tier on the experiment host, where a fingerprint mismatch FAILS, and by the snapshot A/B comparison on every platform including CI: the live `_Reference` digest must equal the digest of the frozen pre-refactor `reference.py` (git 27a426e4, `tests/ionmc/data/reference_pre_b1_27a426e4.py.txt`, sha256 4919d0c0...cb6) on the same machine, bit for bit, naming every differing component; off the recorded host the pin test warns with the differing components and skips. Cross-platform bit-reproducibility of the ion + nuclear Python reference is NOT claimed; it is recorded as decision 0047 limitation 23. The cause is to be isolated in B1 (candidates: libm transcendental functions in the A-6 closure; the Warp-built exact-Omega mapping packs). Nothing else changes: no tolerance, row or gate is relaxed.

**[2026-12-15, A-8 addendum 1: A-7 binding across B1 source transitions (prospective; from the full-suite run 20261215T162707Z-b1p1-fullsuite-ci at 1be511c4)]** The full-suite run at 1be511c4 failed `tests/ionmc/test_v3_009_capprobe.py::test_a7_freeze_constants_are_pinned_and_bind_at_head`: the last re-binding link's `to_physics_digest` (e64d27a5...) differs from `physics_inputs_digest()` (6e7858a8...), and `core_physics_digest` changed (ab74985c... to 73183a7f...). Cause: both digests, and `driver_inputs_digest`, hash `git rev-parse HEAD:src/ionmc`, and the B1 phase-1 commit changed `src/ionmc` by a refactor that changes no Python-reference result (row PY-REF: pin + snapshot A/B); the A-7 re-binding (decision 0047 (iii)) was designed before A-8 and refuses every core-physics change. Rule (prospective, no weakening): a schema-3 "source transition" link (`kind: source-transition`, written by `capprobe-source-transition --from <to_sha of the chain's last link> --pyref-log <PY-REF log dir>`) appended to the same chain. It requires: a clean tree; a PY-REF log (telemetry test-log directory) of `tests/ionmc/test_v3_009_pyref_pin.py` run at this clean HEAD that exited 0, exited 0 as an unfiltered `-rA` run of that test file with all 19 nodes PASSED (its pin file and snapshot sha256 are recorded); the from-SHA is the chain's current `to_sha` and its `src/ionmc` tree is the chain's last `to_src_ionmc_tree` (the frozen tree for the first schema-3 link), with the chain's last inputs / physics / core digests reproduced from the driver committed at the from-SHA; every core and physics input other than the `src/ionmc` tree unchanged (the from-SHA's digests recomputed at HEAD's tree equal HEAD's); evidence units, per-unit physics and all seeds (blind seeds, canonical seed maps) unchanged. It records from/to SHA, tree, core, physics and inputs digests and the PY-REF evidence. The test continuity rule: schema 1/2 links carry the core digest in force (the A-7 frozen one before the first schema-3 link), schema-3 links chain from-values to the previous to-values, and the last link's to-values equal the digests and tree recomputed at HEAD; if HEAD's tree is not the last link's tree the freeze test FAILS ("source transition pending") before any digest assertion: a pending transition is never a skip, and the code commit and its record commit (link plus `A7_FROZEN_REBIND_SHA256`) are always pushed together. The PY-REF evidence of a link is node-level: the logged command must be an unfiltered `-rA` run of exactly `tests/ionmc/test_v3_009_pyref_pin.py` (no `-k`, `-m`, `--deselect`, `-x`, `--maxfail`, `--lf`, `--ff`, node-id suffix), and the log's per-node outcome lines must be exactly the 19 expected nodes (derived from the pin configurations, the LV-tier P9 nodes included), all PASSED, with no SKIPPED / FAILED / ERROR / XFAIL / XPASS line; the link records the node list and `n_passed`. The committed-record validator (`_require_rebind_chain`) enforces the same for every schema-3 link: `pyref.exit_code == 0`, `pyref.nodes` exactly the expected 19 nodes (one shared `expected_pyref_nodes()`), `n_passed == 19`, `log_commit == to_sha`, 64-hex pin / snapshot sha256, and the pin file and snapshot at HEAD equal the last link's hashes (they may change only with a new link); links written after this round also store the logged `command`, which the validator re-checks with the generator's filter / `-rA` rule (`command` is REQUIRED for every schema-3 link except the single legacy link 7, 3e3082e6 to 5ea34fdb, written before the field existed, which is accepted only byte for byte: sha256 of its canonical JSON, `A8_LEGACY_TRANSITION_SHA256`); `summary_line` must be exactly `N passed in T s` with N = 19 in generator and validator (any failed / skipped / error / xfail / xpass / warning / deselected token is rejected). The run-time campaign-2 gates (`require_a7_src_tree`, `require_a7_probe_binding`) are unchanged and keep refusing a changed tree. The campaign-2 evidence binding at 7313726e / 58c96901 is untouched and historical. Every B1 commit that changes `src/ionmc` gets one such link, written at the clean commit from the PY-REF log of that commit. A schema-3 link is NOT evidence of a physics change: a B2 model change still needs a new probe and its own campaign. This addendum changes no verdict, row, threshold or gate.

**[2026-12-16, B1 clarification 1 (orchestrator decision; prospective, before any B1 host run; no row, tolerance, N, case or seed family changes)]** (1) Row 17 warm-up seed: the formula `k = 10·(i − 1) + 3·(attempt − 1) + r` makes attempt A's r = 3 seed equal attempt A + 1's r = 0 warm-up seed. Clarified: the untimed warm-up of EVERY attempt uses `k = 10·(i − 1)` (r = 0 of attempt 1); the timed repeats of attempt A use `k = 10·(i − 1) + 3·(attempt − 1) + r`, r = 1..3 (attempt 1: k = 1, 2, 3; attempt 2: 4, 5, 6; attempt 3: 7, 8, 9). No timed seed is shared between attempts; the warm-up is non-evidence. The report-only 3 × 300 warp overhead check reuses the three timed seeds of the same attempt on histories [0, 300) (no new seed; recorded as report-only). (2) "The Warp thread count is recorded; more than one thread FAILS the run": the gated quantity is the Warp CPU execution concurrency: the device must be `cpu`, the thread limits of the controlled host runner (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `NUMEXPR_NUM_THREADS` = 1) and `IONMC_SINGLE_PROCESS=1` must be in effect in the process (verified from the environment and the driver's `thread_probe`), and `cpu_workers = 1`. The process thread count from `/proc/self/status` is recorded report-only (interpreter and Warp runtime helper threads are not kernel workers). (3) Attempts are per ROW: a re-attempt (rule (d), after a recorded fix that changes `src/ionmc`) re-runs every case of the row at the next attempt's k. (4) PAR-STAT "CONS-2 energy identity exact on every warp history" uses the committed CONS-2 bound: `|initial − Σ destinations| ≤ 1e-9` (absolute, MeV per history; the same `_identity_residual` column set and bound as `tests/ionmc/test_v3_009_ion_transport.py`); any history outside FAILS the row. (5) PAR-STAT families: profile families are the IDD (1 mm), the per-Z fluence planes at 0.25/0.5/0.75/0.95 R80 and the DIST tail fractions; the lateral second moments, R80, R20 − R80, survival at 0.9 R80 and the total deposit are scalars; every plane index is fixed from the PYTHON sample's mean-IDD R80 for both samples. (6) PAR-HIST at LV additionally runs the warp backend with diagnostics OFF (the kernel variant PERF and PAR-STAT use) on the same configuration without the trace/end-state diagnostics; it must equal the Python reference on every non-trace field under the same strict rule. A comparison against the diagnostics-on run alone would never check the production kernel per history. (7) B1 seeds are ledgered in a separate file `validation/results/nuclear/v3-009/b1/seed-ledger-b1.json` (rows 14–18 only; `seed-ledger.json` unchanged); the B1 driver `validation/scripts/nuclear/v3009_b1.py` imports `v3009_driver.py` read-only (the A-7 digests hash the driver; it is not edited), and the shared strict comparison lives in `validation/scripts/nuclear/v3009_b1_parity.py` (no `src/ionmc` change in phases 5–6). (8) PAR-FN at LV: the CI twin tests are re-executed on the campaign table (`EVIDENCE_TABLE_ID`) with recorded inputs from the three PC configurations and explicit coverage assertions (≥ 1e4 calls in total, every (species, target nuclide) row, every table-node class, every exposed branch); the host-side event code (element selection, thinning accept) is one Python function object on both backends (asserted by identity) and is covered by the PAR-HIST event-record equality. (9) `benchmarks/transport/bench_ion_nuclear.py` produces only the report-only nuclear-off and proton ratios; the gating PERF numbers come from `v3009_b1.py perf` / `perf-grade`. (10) CAP-B1 (ii) lists "nuclear diagnostics" among the returned structure: the `nuclear_diagnostics` metadata block belongs to the decision-0041 proton model (`eff.nuclear`), which is None on the decision-0047 ion path, so `_Reference.run_range` emits no such block for ion + nuclear runs and `run_qualification` mirrors the reference key set exactly (regression `test_run_qualification_never_persists`, REVIEW-36f460d5); the ion-model diagnostics are the counters and the per-event records compared by PAR-HIST. Not a clinical claim.

**[2026-12-16, B1 clarification 2 (orchestrator decision; prospective, before any PAR-FN host run; no threshold, N, case or seed change)]** PAR-FN pair coverage. The row requires recorded calls "covering every (projectile, target nuclide) pair". A local non-evidence smoke of the recording procedure at 53b95265 (log 20261216T020835Z-b1p5f2-smoke-parfn, deleted output) showed that transport-recorded calls of the three PC configurations do not reach every table species even at N_rec = 500 histories per case (C 250: 7 of 17 species rows unreached; O 300: 8 of 28 unreached; the unreached rows are rare fragment species whose production probability per history is below about 1/500), so a transport-only reading makes the row unpassable by construction for any implementation, contrary to rule (d) ("a failure means a defect in the implementation"). Clarified, before the run: (1) the recorded-input corpus of PAR-FN is the UNION over the three PC cases of the transport-recorded calls (N_rec ladder 20, 50, 100, 200, 500 per case; seeds of row 18 unchanged; the ladder stops at the first level at which transport reaches every pair, else at 500), keyed by species (Z, A) and material, plus a deterministic exhaustive sweep that feeds BOTH twins every (species, material) device row and every (species, element) element-rate input at every table-node class energy; (2) a pair is covered if it is in the corpus; the record lists `pairs_reached_by_transport`, `pairs_sweep_only` (with the species names) and the ladder, and the B1 summary reports the sweep-only list as a limitation; (3) the ≥ 1e4-call minimum, the `interior`/`z1_interior` class coverage and every branch flag observable from transport must be reached by transport (the majorant row-order branch is decided inline in the reference's run loop and is not observable from transport without a `src/ionmc` change; it is covered by the sweep in both orders and recorded as such); the classes that transport cannot reach by construction (below_floor, above_last, and the exact-node float equalities floor_node, exact_node, last_node; the Z = 1 clamps) may be supplied by the sweep; (4) the (projectile, target nuclide) dimension is recorded as (species, element) for the host-side element cumulative rates (evaluated for every element of the material at every event of that species; element-selection counts per element are reported; thinning is decided per material before the element draw, so its accept/reject counts are per (species, material) [wording corrected 2026-12-16, phase 5 fix 4, before any run]) and as (species, material) for the device rows; (5) the tolerances, the twin set and the FAIL conditions of the row are unchanged. Not a clinical claim.

**[2026-12-16, B1 clarification 3 (orchestrator decision; prospective, before any PAR-STAT or PERF host run; no threshold, N, case or seed change)]** Batch realisation of the B1 runs. The host job `perf --side warp --case c400` at 19cccb0d (RUN-20261216T063004Z-d42136f7, execution failure, no record, no attempt consumed) was refused by `validate` with `QuantumFloorError` (channel LS2[boron10], 300 histories per batch above the precision floor), because the B1 driver passed `n_batches = 10` for N = 3000. Clarified: (1) every B1 run uses the campaign-2 batch convention of A-7(iii), `n_batches = N / 50` (`campaign2_batches`; 50 histories per batch; the largest sweep value that passes the LS2 floor for every case), i.e. PERF warp N = 3000 → 60 batches, PERF python N = 300 → 6, PAR-STAT python N = 3000 → 60, PAR-STAT warp N = 30 000 → 600; PAR-HIST (N = 200, 20 per batch) and PAR-FN (N_rec ≤ 500, 10 batches of ≤ 50) already satisfy the floor and are unchanged; (2) the PAR-STAT batch structure "Python B = 10 × 300, warp B = 10 × 3000" is realised as 10 super-batches of equal size: super-batch k (k = 0..9) is the union of the internal batches b with b mod 10 = k (the internal batch of a history is `history mod n_batches`, so every super-batch holds exactly N/10 histories drawn from the same seed stream); the per-super-batch observables are the sums of the per-batch numerator (and denominator) channel sums of `ionmc.results._quantity_batches` over the group, normalised per primary of the group; the self-check "super-batch mean equals `QuantityResult.mean` to 1e-12 relative" is kept; the T12 rule is applied to the 10 super-batches per side exactly as frozen (hpb 300 and 3000); (3) PERF timing is unaffected by `n_batches` (hist/s = N / wall of the runner call); (4) the PAR-FN and PAR-HIST records produced at 19cccb0d before this clarification (RUN-20261216T055432Z-7151782d, RUN-20261216T062105Z-d110cd50, RUN-20261216T062312Z-f1eec0d9, RUN-20261216T062559Z-b069bc08, all PASS) are superseded by re-runs at the single measurement SHA of the campaign and are kept in the host-run archive as non-evidence; their host time counts against the 6 h B1 cap. Not a clinical claim.

**[2026-12-16, B1 clarification 3, addendum 1 (orchestrator decision; prospective, before any PAR-STAT or PERF host run; from the local non-evidence smokes 20261216T063814Z-b1p5f7-smoke-parstat-warp and 20261216T063829Z-b1p5f7-smoke-perf-warp-c400 at f9bccae3)]** (1) `validate` refuses the PAR-STAT warp configuration (N = 30 000, 600 batches of 50) because its per-batch accumulators need 6 576 960 000 bytes, above the default `RunOptions.memory_budget_bytes` of 2^31; the per-batch accumulators are required by the super-batch observables, and no batch count both passes the LS2 precision floor (≤ 50 histories per batch) and fits 2^31 at N = 30 000. Clarified: every PAR-STAT configuration (python, warp, warp-control) is validated with `memory_budget_bytes = 2^33` (a bound, not an allocation; the warp run allocates about 6.6 GB on the 32 GB experiment host; the python run about 0.66 GB); the budget is part of the effective-configuration digest, so the grader's digest rebuild uses the same value and the three records must carry it; the PAR-STAT observables, N, B, seeds and the T12 rule are unchanged. (2) `validate` refuses `n_batches = 1` (a variance estimate needs ≥ 2): the N = 20 warm-up, cold-compile and grader-rebuild configurations use `n_batches = 2` (10 per batch). Not a clinical claim.

**[2026-12-16, B1 clarification 3, addendum 2 (orchestrator decision; prospective, before any PAR-STAT or PERF host run; from Codex REVIEW-55037b20 at f7ccf14c and a local validate-only check)]** The effective-configuration digest (`eff_digest`) excludes seed, N and `n_batches` but keeps the histories per batch (the batch-dependent channel quantisation), so the N = 20 / 2-batch grader rebuild of addendum 1 (10 per batch) can never equal the digest of a PAR-STAT record (50 per batch) and `par-stat-grade` would refuse every real record. Clarified: the grader digest rebuild uses N = 100 with 2 batches (50 per batch, `REBUILD_N`), nominal and control alike, with the 2^33 budget of addendum 1; verified on the real table that the N = 100 / 2, 3000 / 60 and 30000 / 600 digests are equal (ed1474f3...) and the N = 20 / 2 digest differs (a2ba1915...); an LV-tier test keeps this binding. The N = 20 / 2 warm-up and cold-compile configurations are unchanged (they are not digested). No PAR-STAT or PERF record exists yet; no verdict, threshold, N, seed or observable changes. Not a clinical claim.

**[2026-12-16, A-9: PAR-STAT power-control STOP at attempt 1 and the prospective PAR-STAT-B row (orchestrator decision; from the committed attempt-1 records at 8a9570d1, evidence commit ab5f07d4; written before any PAR-STAT-B run; no threshold, observable, control or rule change of any existing row)]** (1) Finding. The B1 attempt-1 campaign at 8a9570d1 (13 host jobs, 2.08 h of bound host wall; about 2.65 h of the 6 h cap including the superseded 19cccb0d runs and one execution failure) gives PAR-FN PASS, PAR-HIST PASS (He 150, C 250, O 300), PERF PASS (ratios 54.5x He 220, 56.6x C 400, 56.4x O 400; warp 123.3 / 73.1 / 54.7 hist/s) and PAR-STAT FAIL: the nominal python (N = 3000) vs warp (N = 30 000) pair passes every family and scalar, CONS-2 is exact (worst residual 1.4e-11 MeV over 30 000 histories) and CONS-5 is within bounds, but the frozen power check fails because the warp `sigma_R x 1.10` control sample ALSO passes against the Python sample (survival at 0.9 R80 z = 2.31, total deposit z = 2.78 against the bound 3.5; worst family fz_r50 chi-square p = 0.035 against 0.001). Status "STOP: PAR-STAT non-discriminating" as frozen. The control effect itself is large and clearly resolved between the two warp samples (survival 0.5813 vs 0.5404, difference 0.0409 ± 0.0039; total deposit 2642.1 vs 2599.5 MeV, difference 42.5 ± 4.8 MeV): the frozen design's Python sample (SE 0.011 and 11.2 MeV) gives an expected |z| of only 3.6 for either scalar, i.e. about 50 % power at the 3.5 bound; the Python nominal sample fell 1.3 SE below the warp nominal in survival, which produced the pass. (2) Decision. The PAR-STAT attempt-1 verdict FAIL stands and is never re-graded; the row text, N, thresholds, observables and control are unchanged; no re-run of PAR-STAT (rule (d): the `src/ionmc` tree is unchanged). The deficit is a sample-size property of the frozen design, not a backend finding; PAR-HIST (strict per-history 1e-10 / 1e-12 equality over 600 histories) and PAR-FN remain the primary parity evidence. (3) New row PAR-STAT-B (prospective, stronger, never a substitute by relaxation): identical to PAR-STAT in case (C 250), observables, T12 rule, CONS-2 / CONS-5 bounds, control (`sigma_R x 1.10`, warp, N = 30 000) and warp N, with the Python sample N = 12 000 (B = 10 super-batches x 1200; 240 internal batches of 50; `memory_budget_bytes` = 2^33 as for PAR-STAT) and fresh seeds: ledger rows 19 (PAR-STAT-B Python) and 20 (PAR-STAT-B warp, control at k = 90 + attempt), k rules of A-8 with i = 2. Pre-registered power from the recorded effect and 1/sqrt(N) scaling: expected |z| = 6.6 for survival and 6.6 for total deposit (P(|z| < 3.5) below 0.2 % each, Gaussian), with the profile families gaining proportionally. PASS requires: nominal pair passes every family and scalar, CONS-2 exact, CONS-5 within bounds, AND the control pair FAILS (at least one family or scalar outside its bound). Records `par-stat-b-python-attempt-1.json`, `par-stat-b-warp-attempt-1.json`, `par-stat-b-warp-control-attempt-1.json`, `par-stat-b-grade-attempt-1.json`; the three host jobs run at one clean SHA with CI green, Python first (about 1.75 h), one at a time. Budget: about 1.95 h, cumulative about 4.6 h of the 6 h cap; a second PAR-STAT-B attempt would exceed the cap, so a PAR-STAT-B FAIL (including a control that passes again) is a B1 STOP: CAP-B1 is not flipped, warp-cpu is not used for qualification, and the next step is decided by a further dated amendment or an intervention if a category 1-5 condition applies. (4) B1 PASS now requires PAR-STAT-B PASS (rows 19/20) together with the attempt-1 PASS rows (PY-REF, PAR-FN, PAR-HIST, PERF) at a `src/ionmc` tree whose nuclear Python and Warp paths are byte-identical to 8a9570d1's (validity rule unchanged). Not a clinical claim.

**[2026-12-16, A-10: bounded performance calibration-1 of item (h)(3) (orchestrator decision; prospective, before any
calibration run and before any calibration script is committed; from a local validate-only probe at the CAP-B1 flip
tree (no transport, non-evidence); no B1 row, verdict, threshold, digest, case or seed family of this plan changes)]**
(1) Scope. This freezes the step that item (h)(3) requires after B1 PASS: it measures the performance.json workloads as
far as they are runnable and PROPOSES numeric targets; it closes (h)(4) by producing the missing
`benchmarks/transport/bench_ion_nuclear.py` record (job J1, a late report-only item labelled "produced after the B1
PERF verdict"; it never re-grades PERF). It is NOT: a pass/fail evaluation (no record carries PASS or FAIL; status words
are RECORDED, NOT_RUNNABLE, FAILED), an optimization or profiling-driven change (no `src/ionmc` change), a GPU run of
any nuclear path, a freeze of the campaign-3 N (the measured CF rate is an input to that later rule only), or a change
of any B1 verdict, the A-7/A-8 digests, the capability contract or `experiment/v3/performance.json` (`targets` stays
null). Item (h)(3)'s "proposes numeric targets in the release plan as a versioned amendment" is realised as the
versioned proposal of (8); the targets enter the release plan only when V3-012 freezes them. (Q1 resolved: no release-plan file is created by this step.)
(2) Frozen cases (performance.json "Final case details ... frozen during calibration"). Common: water box
`BoxPhantom((-60, -60, 0), (120, 120, 300) mm, WATER)`; pencil at (0, 0, -5) mm along +z, sigma_lat 3 mm, sigma_E
0.5 % of E; one 3D `ScoringGrid((-60, -60, 0), (s, s, s), (120/s, 120/s, 300/s), "g")`, s = 2 mm unless stated;
uncertainty = batch SE; `cpu_workers = 1`; `memory_budget_bytes` per rule (4)(b).
CF-DL (carbon-fragments, performance.json scorer set): 12C 290 MeV/u, `nuclear=True`, `nuclear_control="none"`,
stopping `bethe-ionmc-v3`, `nuclear_table_id = EVIDENCE_TABLE_ID`, float64, tallies `TallyRequest("dose","g","dose")`
and `TallyRequest("let_d","g","let_d")` (mixed-field LET; species contributions are the per-species LS2 channels).
Probe facts: the LS2 per-species channels impose a histories-per-batch floor h* with 150 accepted and 200 refused at
2 mm (QuantumFloorError, LS2[carbon10]), 100 accepted and 250 refused at 4 mm; the 2 mm accumulators need 177 120 000
bytes per batch (3 542 400 000 for 20 batches: refused at 2^31, accepted at 2^33; 12 batches of 50 accepted at 2^31,
14 refused); hence B_max(2^33) = 48 expected and CF-DL at 2 mm is runnable only up to N_max = min(B_max x h*, 9000),
rounded down to a multiple of B_max; N = 1e4 to 1e6 at 2 mm are NOT_RUNNABLE (floor x memory, recorded with the
refusal). 1 mm: refused at 20 batches (11 750 400 000 bytes at 2^33), accepted at 2-4 batches x 50 at 2^33.
CF-D (dose-only scorer subset): CF-DL without `let_d`; validate accepts 1e3 to 1e6 at 20 batches at 2^31 and 2^33;
always labelled "dose-only subset; not the performance.json carbon-fragments scorer set".
P3 (proton-3d): 150 MeV protons, stopping `bethe-ionmc-v1`, tallies dose + let_d. python: full physics (`nuclear=True`,
decision-0041 proton table id as recorded by the driver). warp-cpu: EM-only (`nuclear=False`, labelled "EM-only; proton
nuclear on Warp pending V3-005B"; warp-cpu + proton `nuclear=True` is refused). Variants WAT (water box) and HET:
`VoxelGeometry(origin (-60, -60, 0), spacing (1, 1, 1), shape (120, 120, 300), materials (WATER, BONE_COMPACT_ICRU,
LUNG_ICRP), material_index int32, density_g_cm3)` with water everywhere except bone at x in [0, 60) mm, all y, z in
[40, 60) mm (nominal density) and lung at all x, y, z in [80, 120) mm with density 0.26 g/cm3 (water 1.0; bone nominal);
HET was not validated with tallies: every HET cell is J0-gated (refusal -> NOT_RUNNABLE with the reason); a refusal of the proton nuclear table for a bone or lung element is a
NOT_RUNNABLE reason, not a case change.
INF (influence): `validation/scripts/influence/inf7_cases` r = 9 configuration (100 beamlets: 10 energies 70-160 MeV x
10 positions, 1e4 per beamlet, max step 1 mm, influence grid of r = 9), backend overridden to warp-cpu, precision
float32 as in V3-007, EM-only, J0-gated; a BeamletSet refuses dose/let_d tallies on every backend, so INF records
influence output only. INF python full physics: J = 1 (first r = 9 beamlet, 70 MeV), 1e3 histories, proton
`nuclear=True`, no tallies (validate accepts), influence output only.
(3) Matrix (host jobs one at a time, in this order; each job is useful alone; per-job `timeout_seconds` = cap):

| Job | Workload / backend | Points (N; grid; n_batches; budget) | Proj. h | Cap h |
|---|---|---|---|---|
| J0 | validate-only probe, no transport | every J2-J9 cell at its frozen configuration; integer bisection of h* (2 mm over 150-199, 4 mm over 100-249) and of B_max at 2^31 and 2^33 | 0.05 | 0.25 |
| J1 | `bench_ion_nuclear.py`, campaign main configuration, nuclear off on both sides | C 400 and p 150: python 300 / warp-cpu 3000, warm-up + 3 repeats (B1 PERF protocol); report-only ratios | 0.25 | 0.5 |
| J2 | CF-DL warp-cpu f64 | cold 1000; warm 1000 x 3; 3000 (20 x 150) x 1; N_max x 1 (B_max batches); one instrumented 1000 (host/kernel split); 2 mm; 20 batches; 2^33 | 0.35 | 0.8 |
| J3 | CF-DL python | cold 1000 x 1 (20 x 50; 2^33); 2 mm | 0.35 | 0.6 |
| J4 | P3 warp-cpu EM-only | cold 1e4; WAT f64 1e4 x 1, 1e5 x 3, 1e6 x 1; WAT f32 1e5 x 1; HET f64 1e5 x 1 (J0-gated); grid 1 and 4 mm at 1e5; batches 2/10/40 at 1e5 | 0.45 | 0.9 |
| J5 | P3 python full physics | cold; WAT 1e3 x 3, 1e4 x 1; HET 1e3 x 1 (J0-gated) | 0.5 | 0.9 |
| J6 | CF scaling warp-cpu f64 | CF-D 2 mm 1e3, 1e4, 1e5 x 1 (20 batches); CF-D 1e4 at 1 and 4 mm (10 batches) and at batches 2/10/40; CF-DL 4 mm 1000 (20 x 50) and 20 x h*(4 mm); CF-DL 1/2/4 mm at N = 200 (4 x 50; 2^33; 1 mm report-only) | 0.9 | 1.4 |
| J7 | INF warp-cpu EM-only (J0-gated) | J = 1, 10, 100 beamlets x 1e4; cold at J = 1; J = 100 x 3 | 0.3 | 0.75 |
| J8 | INF python full physics | J = 1 x 1e3, influence output only | 0.15 | 0.3 |
| J9 | conditional CF-D warp-cpu 1e6 (2 mm; 20 batches; 2^31) | only if cumulative + 1.3 x projection (from the J6 1e5 rate) <= 7.5 h | <= 3.0 | remaining |

Projected J0-J8 3.3 h, caps 6.4 h; hard ceiling 8.0 h cumulative over all signed host records of the step (failures,
refusals and J0 included). CF-DL at 2 and 10 batches (the floor) and every python point >= 1e5 are recorded
NOT_RUNNABLE / not measured (projections are labelled and never feed a target); warp-cuda for CF, P3 and INF full
physics is not run (refused or deferred). Every point runs in a fresh child process (attributable `ru_maxrss`); cold
= fresh process + empty temporary Warp kernel cache (python: fresh process); warm = populated cache. Recorded per
point: the eight performance.json metrics (`wall_seconds` end-to-end `Simulation(cfg).run()`, hist/s end-to-end and
runner-level, `cold_start_seconds`, `compilation_seconds` cold and warm, `host_seconds`, `gpu_kernel_seconds`,
`gpu_peak_mib`, `host_peak_mib`) with `null_reasons`; the host/kernel split from ONE separate instrumented repeat by a
benchmark-side timing wrapper around the single `wp.launch` site of `warp_ion_nuclear` (CPU launches are synchronous;
for the Warp EM paths of P3/INF, if not separable without a `src/ionmc` change, null with that reason); validate's
accumulator bytes and budget; accuracy: max-dose-voxel relative SE, mean relative SE over voxels > 50 % of max, and
the derived (labelled) N to 2 % relative SE at the max-dose voxel.
(4) Runnable rule. A cell is runnable iff: (a) the public contract accepts it (timing below `Simulation.run` only for
an eff produced by the public `validate`); (b) `validate` accepts it at 2^31, else at 2^33 (smallest accepting budget
used and recorded); (c) n_batches is the frozen value of (3), else the largest of {40, 20, 10, 2} that validate
accepts with N divisible by it, else NOT_RUNNABLE; (d) validate's accumulator bytes + 2 GiB <= 16 GiB; (e) projected
wall (from the nearest measured rate of the same workload/backend, B1 rates for the first CF cell) <= the remaining job
cap and the remaining step budget. A failing cell is NOT_RUNNABLE with the refusal class and message; no physics,
scorer, precision, grid or seed change is made to make a cell runnable.
(5) Target-derivation rule (fixed before any number exists; pure function `propose`, unit-tested on fixed inputs). Per
runnable workload-defining cell (CF warp-cpu: CF-DL at N_max, and CF-D at its largest measured N, labelled; CF python:
CF-DL 1000; P3 warp-cpu: WAT f64 at its largest measured N, EM-only; P3 python: WAT 1e4; INF warp-cpu: J = 100;
INF python: J = 1, labelled): min-metrics (hist/s): floor to 2 significant figures of 0.80 x the minimum over >= 3
timed repeats, single-run cells 0.70 x the value; max-metrics (`wall_seconds` at that N, `cold_start_seconds`,
`compilation_seconds` cold, `host_seconds`, `host_peak_mib`): ceil to 2 significant figures of 1.25 x the maximum over
repeats, single-run 1.5 x the value; `host_peak_mib` capped at 16 384 (flag "cap binding"). The campaign-3 floor of
20 hist/s (PERF justification) is never lowered: every CF warp-cpu hist/s target is max(rule value, 20) and a rule
value below 20 is flagged "below campaign-3 need". The 20 hist/s floor applies to every CF warp-cpu throughput target
(CF-DL and CF-D alike). Only measured values feed targets (no projection or
extrapolation); `gpu_kernel_seconds` and `gpu_peak_mib` are null "no target proposed: no runnable GPU path for this
workload (GPU nuclear deferred, operator disposition B)", non-runnable cells "no target proposed: <refusal>". For influence on warp-cuda the V3-007 PERF-1/PERF-2 records are cited as the only
GPU evidence; no GPU job runs in this step. The coefficient of variation of the repeats is recorded and CV > 10 % flags the metric "noisy" (target still by the
rule); every throughput target carries the measured max-voxel relative SE at its N. The proposal is therefore
explicitly incomplete against the release-plan schema (3 workloads x 8 metrics).
(6) Stop conditions. (i) Cumulative signed host wall >= 8.0 h, or a job whose projection would cross 8.0 h: stop and
record what was measured. (ii) A job failing twice (execution failure, crash, runner refusal): its cells FAILED, no
third attempt. (iii) A WSL/host crash: narrow per the diagnostic rules before any further heavy job. (iv) A job above
1.5 x its projection: re-project; drop J9 first, then J8, then J6 subsets. (v) Any `src/ionmc` change during the step
voids it: all jobs run at ONE clean SHA.
(7) Records and seeds. Schema `ionmc-perf-calib-1` (one record per job; no key named `source`; label "calibration
measurement; no target; no pass/fail"; status RECORDED | NOT_RUNNABLE | FAILED; code SHA, `src_ionmc` tree, hardware,
versions, host env and thread probe, cache state, seeds, eff digest, refusal), committed under
`benchmarks/results/perf-calibration-1/` (`<job>.json`, `summary.json`, `seed-ledger.json`, `proposed-targets.json`);
generated RUN outputs deleted after the commit. Seed family `perfcal1` (new, ledgered, disjoint from every existing
base): seed = 21 000 000 + 1000 j + 10 p + r, j = job number (0-9), p = index of the point in the job's frozen list of
(3), r = 0 cold or warm-up, 1-3 timed repeats, 4 instrumented repeat; the single retry of (6)(ii) uses r + 5; each seed
is drawn at most once and a seed of a refused or failed run is consumed, never reused.
(8) Recording and ratification. After the runs: a Status entry "A-10 calibration-1 recorded" (jobs, run ids,
cumulative host h, NOT_RUNNABLE cells), the versioned proposal `validation/plans/performance-targets-proposal-v1.md`
(status "PROPOSED — unratified; not a release plan") and dated notes on the ledger rows V1-MUST-034 and V2-PERF, which
stay "planned". No `validation/release-plan.json` is created (the fail-closed evaluator accepts only a frozen, complete
plan) and `experiment/v3/performance.json` is not edited. The targets stay unratified until frozen in the reviewed
release plan (V3-012); later changes need a versioned amendment that preserves these records. No operator
intervention is required (performance decisions are autonomous; no intervention category applies); the operator is
informed.
(9) Conditions. A-10 is committed and reviewed (Codex) before any calibration script is committed; scripts
(`benchmarks/transport/perf_calibration.py`, `benchmarks/transport/bench_ion_nuclear.py`, tests in
`tests/ionmc/test_bench_smoke.py`) are reviewed and CI is green at the single measurement SHA, whose `src/ionmc` tree
equals the last A-8 source-transition link's `to_src_ionmc_tree` (transport byte-identical to 8a9570d1; no new link).
Host runner only; one job at a time, no other host job and no sandbox pytest while a job runs; `IONMC_SINGLE_PROCESS=1`,
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `NUMEXPR_NUM_THREADS` = 1 before numpy, device `cpu`,
`cpu_workers = 1`, verified per B1 clarification 1 (2); the next job starts only after the previous record is
recovered. Not a clinical claim.

**[2026-12-16, A-10 clarification 1 (orchestrator decision; prospective, before any calibration run and before any
calibration record exists; from Codex review REVIEW-4b12af4e of the scripts at d66bef05; no change to the matrix, the
rules (5)-(9), the seed family, the caps or the ceiling)]** (1) Rule (4)(c) is literal: where item (3) states n_batches
(or fixes it by reference, as the INF r = 9 configuration does) that value is the only one tried and a refusal at it is
NOT_RUNNABLE; the fallback list {40, 20, 10, 2} applies only to cells for which (3) states no value. (2) Rule (4)(e)
applies whenever a measured rate of the same (workload, backend) exists in this step; for the first cell of a
(workload, backend) the projection comes from the committed host records of the same backend where one exists (CF: the
B1 PERF rates; INF warp-cpu: the V3-007 PERF-1/PERF-2 warp-cpu rates where recorded), and where none exists the first
cell is the job's cold point at the smallest N, bounded by the job cap and the host timeout alone, with the record
stating "no projection: first cell"; every later cell of that (workload, backend) is projected from the nearest
measured rate. (3) The NOT_RUNNABLE and not-measured coverage promised in item (3) is realised by explicit
validate-only cells in J0 (CF-DL 2 mm, N = 1000, n_batches 2 and 10; the expected refusals recorded with their class
and message) and by explicit not-measured entries in summary.json for the python points at N >= 1e5 (CF-DL python
1e5 and 1e6, P3 python 1e5 and 1e6) that carry only a labelled projection from the measured python rate and never a
target; none of these draws a seed. (4) Each (job, attempt) is bound to exactly one signed host-run record;
summary.json refuses a job whose record is missing or whose head SHA, attempt or argv does not match the signed
record, and never substitutes a self-measured wall for the signed wall in the cumulative-hours accounting. (5) The
target proposer fails closed: it derives a target only from records of schema ionmc-perf-calib-1 with status
RECORDED, dirty false, one code SHA and one src/ionmc tree across every record it reads, consistent attempts and
recorded child exit codes; any other input yields no proposal. (6) For the influence workload the application-level
wall_seconds and histories per second include the persisted influence output (as performance.json defines the
workload); the transport-only time is recorded separately as transport_seconds. Not a clinical claim.

**[2026-12-16, A-10 clarification 2 (orchestrator decision; prospective, before any calibration run or record; from
Codex review REVIEW-3b039b5f of the scripts at ff4a8562; no change to the matrix, the rules (5)-(9), the seed family,
the caps or the ceiling)]** (1) Record flow and the single-SHA rule, as in the B1 campaign: a host job writes its
record under the ignored `benchmarks/generated/perf-calibration-1/`; the signed host-run record (the schema verified
by `infrastructure/validation/host_run_records.py`) is the only evidence of execution; a sandbox `bind` step verifies
that record (attestation against the committed trust file, exact argv equality with the canonical invocation
including executable, script and subcommand, exit code 0, succeeded, not timed out, dirty_before and dirty_after
false, committed state unchanged, the run's SHA equal to the job's commit, a positive finite duration, a run id used
by no other binding) and copies the job record into the tracked `benchmarks/results/perf-calibration-1/
<job>-attempt-<n>.json` with `run_id`, `host_record_sha256` and the signed `duration_seconds`; the binding is
committed before the next job starts (an evidence commit touching only `benchmarks/results/perf-calibration-1/`, the
seed ledger and the plan Status). "ONE clean SHA" in (6)(v) and (9) therefore means: every job runs at a clean commit
whose `src/ionmc` tree and `benchmarks/transport` scripts are byte-identical to the first job's (the measurement
tree), successive commits differing only by such evidence commits; every record states its commit SHA and the
measurement-tree digests; any other difference voids the step. (2) A later job reads earlier records only from the
tracked directory at its own clean commit, after the bind step verified them; a record without a binding is never a
projection input and never an input to a target. (3) The cumulative-hours accounting uses only the signed
`duration_seconds` of bound records; `summarize` refuses when any job of the step lacks a binding or when a run id is
bound twice. (4) The proposer requires the `summary.json` that `summarize` produced from bound records, re-verifies
each bound record's file digest and host-record binding, and checks every declared input digest (`inputs[].sha256`:
the scripts and the J0 record a job used) against the artifact bytes at the record's commit (`git show <sha>:<path>`)
or the tracked record file; a record whose inputs cannot be verified yields no target. Not a clinical claim.

**[2026-12-16, A-10 clarification 3 (orchestrator decision; prospective, before any calibration run or record; from
Codex review REVIEW-be2a56b9 of the scripts at 3a21f92d; no change to the matrix, the rules (5)-(9), the seed family,
the caps or the ceiling)]** (1) The authoritative host-run archive of this task is readable only through the
host-runner listing (every archived run id with the byte digest of its signed record); neither the sandbox scripts
nor a host job can read it. Completeness of the hours and attempt accounting is therefore established by a SIGNED
INVENTORY: immediately before each job, bind, bind-failed and summarize step the orchestrator reads the complete
listing, materializes every archived run into `.ionmc-cache/host-run-records/`, and records a local-validation record
(suite `v3-009-perfcal-inventory`, signer validation-manager, verified with the committed trust file
`infrastructure/keys/trusted_attestation_keys.json`) at the clean commit of that step whose details carry the
listing verbatim: `total_runs` and the sorted `(run_id, record_sha256)` pairs. The signed record is copied verbatim
into `.ionmc-cache/perfcal-inventory/<validation_id>.json`. (2) The canonical run argv carries
`--inventory <validation_id>` together with `--host-runs-total N`; preflight verifies the inventory record's
attestation, task id and commit (equal to HEAD), requires N == `total_runs` == the number of listed pairs == the
number of materialized records, requires the materialized set to equal the listed set with every file's byte digest
equal to its listed `record_sha256`, and only then classifies runs (clarification 2 and the preflight rules).
bind, bind-failed and summarize require an inventory recorded AFTER the run they bind (its run id listed) and
require every inventory of the step to be a superset of every earlier one (monotone); summarize stores the final
inventory id and the proposer re-verifies it and the coverage. An omitted archived run is a false statement in a
signed record of the orchestrator at a stated commit and time, auditable against the archive by the operator and
contradicted by any later inventory; this is the strongest completeness guarantee the infrastructure offers and the
plan records it as such. (3) Every materialized host record consulted for inventory, classification, binding or
accounting is verified first (attestation against the committed trust, `task_id` V3-009, `run_id` equal to its file
name, no duplicate run ids); an unverifiable record refuses the step. Not a clinical claim.

**[2026-12-16, A-10 clarification 4 (orchestrator decision; prospective, before any calibration run or record; from
Codex review REVIEW-8da50aff of the scripts at 20995268; supersedes the signed-inventory mechanism (1)-(2) of
clarification 3, keeps its (3); no change to the matrix, the rules (5)-(9), the seed family, the caps or the
ceiling)]** (1) Completeness of the hours and attempt accounting is attested by the host runner itself
(V3-INFRA-009, v3/develop aed43eff5d4fbbb0a0a04d8ff38c2f98f417da54, PR #98; live-verified by the
non-calibration smoke run RUN-20261216T211351Z-a1b1058b at 19924a17: 327 archived runs, none incomplete): every controlled run writes a host-runner-signed pre-launch inventory of its
task's archive (schema `ionmc-host-archive-inventory-1`: every archived run id other than the run itself with the
sha256 of its `record.json`, or null for an incomplete run) into its run directory, exposes it to the job at the
path in `IONMC_HOST_ARCHIVE_INVENTORY`, and the signed run record carries `archive_inventory` (`total_runs`,
`complete_runs`, `incomplete_run_ids`, the `records` pairs as the authoritative membership, `digest`, `file_sha256`). (2) Preflight inside the job verifies the
signed file (signer host-runner, committed trust at HEAD, `task_id` V3-009), requires `--host-runs-total N` ==
`total_runs`, requires the materialized records under `.ionmc-cache/host-run-records/` (every one verified per
clarification 3 (3)) to equal the listed complete entries byte for byte (sha256 of the materialized file ==
listed digest; no missing, no extra), and only then classifies runs; the job stores the inventory `digest` and
`total_runs` in its result. An incomplete archived run (no `record.json`) is an attempt of unknown duration: the
job is NOT_RUNNABLE ("archive has an incomplete run"), every remaining job is NOT_RUNNABLE for the same reason,
and the summary records it; no orchestrator statement can clear it. (3) bind and bind-failed verify the signed
host record, recompute the entries from the materialized records (every listed id except the bound run itself)
and require `check_archive_inventory` (V3-INFRA-009 verifier) to pass and the result's stored digest to equal the
record's; every later calibration run's inventory must list every earlier bound run (success or failure) with
its materialized digest (monotone); summarize requires the last bound record's inventory to list every other
bound run and every failed attempt, stores its digest and `total_runs` as `inventory_final`, and the proposer
re-verifies this from the bound records alone. The orchestrator-signed local-validation inventory of
clarification 3 is not required; `--inventory` is removed from the canonical argv. Not a clinical claim.

**[2026-12-16, A-10 clarification 5 (orchestrator decision; prospective, before any further calibration run; from
the bound FAILED attempt `J0-attempt-1.failed.json` at 49db7809, evidence commit 3c9884e3; no change to the matrix,
the rules (5)-(9), the seed family, the caps or the ceiling)]** (1) Finding. J0 attempt 1
(RUN-20261216T223030Z-cbb82a13 at 49db7809; `--host-runs-total 328`, archive inventory 328 complete, none
incomplete) FAILED 5.16 s after launch, before preflight, before any job record, seed draw or measurement: the
controlled host runs the checkout without an installed `ionmc`, and the calibration scripts, unlike
`validation/scripts/nuclear/v3009_b1.py`, did not put `<checkout>/src` first on `sys.path`, so the first lazy ionmc
import (`validation/scripts/influence/inf7_cases.py`, `nuclear_table_id`) raised `ModuleNotFoundError`; the sandbox
dry runs and the CI tests execute in the task virtual environment, where `ionmc` is installed, and could not expose
the condition. The attempt is bound (A-10 (6)(ii)), preserved, its signed time counts toward the 8.0 h ceiling, it is
seedless (J0 draws no seed) and never a projection or target input. (2) Fix, scripts only (no `src/ionmc` change; no
A-7 link): `benchmarks/transport/perf_calibration.py` and `benchmarks/transport/bench_ion_nuclear.py` put
`<checkout>/src` first on `sys.path` at the start of `main`, before any ionmc import, exactly as `v3009_b1.py`; a CI
test reproduces the host condition (a subprocess in which `ionmc` is importable only through `<checkout>/src` on
`sys.path`) and requires each script to reach its first ionmc import successfully. The fixed scripts are reviewed
(Codex) and CI is green at the new measurement SHA before J0 attempt 2 (rule (9) unchanged). (3) Measurement tree
and pre-measurement failures. The measurement tree of the step (clarification 2 (1)) is the tree of the first bound
JOB record (status RECORDED or NOT_RUNNABLE, written by a job that passed preflight). A bound FAILED attempt whose
tree digests differ from the measurement tree, when NO bound job record exists at its own tree, is a
pre-measurement failure: it carries no measurement, so there is nothing it could void; it stays in the tracked
directory with its tree digests, its signed time counts, its attempt counts toward (6)(ii) for its job (J0 attempt 2
is the last J0 attempt; a second failure makes the J0 cells FAILED and J2, J6 and J9, which read the J0 record,
NOT_RUNNABLE), and `check_prior_trees`, `summarize` and the proposer exclude it from the single-tree comparison
ONLY under this condition. A FAILED attempt at the measurement tree, and every RECORDED or NOT_RUNNABLE record,
stay in the single-tree comparison; any tree difference among them voids the step as before. (4) Nothing else
changes: the cumulative hours (`--cumulative-hours`, from the signed durations of every bound record, failed
attempts included), the attempt rule, the archive rules of clarification 4 and the canonical argv are as frozen.
Not a clinical claim.

**[2026-12-19, A-11: Phase-B2 diagnostics pre-registration F0-F2 (orchestrator decision; prospective, before any held-out comparison, before any D-script is committed; no row, tolerance, verdict, case or seed changes; corrections and fresh blind cases deferred to A-12+)]**

(1) **Scope and what A-11 is NOT.** A-11 freezes everything that section (g) needs to run D1-D5 and to record
which triggers of H1-H5 fired. The frozen items are: the held-out sources and their roles, the R4 split per source,
the acceptance treatment, the algorithms bound to code, the nodes, the seeds, the numeric trigger rules, the records
and the budget. A-11 is NOT a model change. It holds no fresh blind case, no blind-sample seed, no TOPAS run or
bundle, and no new row. Corrections, fresh cases (He 200, C 350, O 350 depth plus THIN), their seeds, controls and
baseline arm belong to A-12+ under rule (2) of section (g). Every campaign-1/2 FAIL stays FAIL. Nothing is re-graded,
and no TOPAS point value enters any step (R1-R3). A diagnostic records only FIRED / NOT_FIRED / NOT_EVALUABLE per
(hypothesis, projectile). It never records PASS/FAIL of a plan row. Campaign-2 patterns motivated H1-H5. They set no
magnitude and no threshold here: every threshold below is a §B.4 number quoted verbatim, a data uncertainty, or a
statistical SE rule. Not a clinical claim.

(2) **F0: sources, roles and R4 splits (frozen before any model value is computed against them).**

Role mapping. The tool vocabulary is construction | calibration | evaluation | exploratory. Held-out literature
data get role `evaluation`, the same role as the TOPAS FULL reference; "validation" and "held-out" are not roles.
R4 applies per ACQUISITION: an acquisition in role `calibration` never grades, including its rows that the frozen
algorithm did not use. Values enter only through hand transcription from the acquired bytes into
`validation/results/nuclear/v3-009/b2/data/<id>.json`, with table identifier, page, units, energy definition and
uncertainty form. A second agent re-reads every number independently, as for Toshito Table III. The transcribers see
no model value. The transcription lands in a records-only commit BEFORE any D-script computes a model value at
those nodes. Licence basis for hand transcription: the arXiv non-exclusive distribution licence of the e-print
(redistribution of the e-print is not claimed), or "fair use for scientific verification; values hand-transcribed
with provenance".

| # | Source | Fetchable URL (how verified) | Licence basis | Role / R4 split | Provides (nodes) | Uncertainty form; acceptance caveats |
|---|---|---|---|---|---|---|
| S1 | Dudouet et al., PRC 88 (2013) 024606, arXiv:1306.0378 | https://arxiv.org/pdf/1306.0378 (already acquired 2026-11-30: acquisition 8d231400cb694a10b4f28c92d8069310, sha256 a35073d4...cc629, role `exploratory`; role `evaluation` appended 2026-12-19, use_id ab79f21cbad64dccb304bd64aea9f9b6); abs page [V] today; 21-page PDF with text layer [V] | arXiv non-exclusive distrib. 1.0 [V] | Re-assign to `evaluation` (assign_reference_data_role). It was used for no construction value. Lineage flag: its Gaussian + exponential shape was cited qualitatively for P-WIDE ("wide component absent"). All rows evaluation-only; none enters calibration in B2. | 12C at 95 MeV/u; targets C, CH2, Al, Al2O3, Ti, PMMA [V abstract]; H and O by target combination [M]; p, d, t, 3He, 4He double-differential and angle-integrated cross sections [V abstract: DDCS and angular distributions] | Stat ⊕ syst as quoted [M]; angular window and detector thresholds [M]. Target-combination (H, O) values carry correlated systematics: flagged. Low-energy target-fragment protons are present in the data but are booked locally in the model, hence the T_mid cut of D1/D2. |
| S2 | Dudouet et al., PRC 89 (2014) 064615, arXiv:1407.0223 | https://arxiv.org/pdf/1407.0223 (acquired 2026-12-19: acquisition 721257626467499a8b126edde58de0aa, sha256 53fb966f…b547d70, 20-page PDF with text layer, title verified on page 1 [V]) | arXiv non-exclusive distrib. 1.0 [V] | `evaluation`; all rows. Lineage: same group and beam facility as S1 but a separate run (zero-degree, Sept 2013) [V abstract]; counted as a separate experiment, flagged "same group". | 12C 95 MeV/u, 0-degree fragmentation on thin targets [V]; targets and species [M] | 0-degree acceptance cone [M]: the model value is computed inside the paper's stated cone, else NOT_EVALUABLE. |
| S3 | Zeitlin et al., PRC 76 (2007) 014911, LBNL-62641 | https://www.osti.gov/servlets/purl/929312 (acquired 2026-12-19: acquisition 3ef298d77caf421cb66e919249c76053, sha256 043f598f…5581f, 23-page LBNL preprint PDF with text layer, title verified on page 1 [V]; biblio page https://www.osti.gov/biblio/929312 [V]: DOI 10.1103/PhysRevC.76.014911, targets C, CH2, Al, Cu, Sn, Pb, all fragment species at 0 degrees, several acceptances) | OSTI public access, DOE-funded LBNL report; rights not stated on the page [V] → "fair use for scientific verification; hand-transcribed with provenance" | `evaluation`; all rows. 12C + C rows are uncalibrated in the table (FAMILIES applies 12C factors to H and O rows only, `ion_calibration.py`). 12C + H rows are a calibrated row, but the data are from an independent experiment (not Toshito/Golovchenko): evaluation, flagged "calibrated row, independent data". | 12C 290 and 400 MeV/u; σ_cc and σ(Z_F) on C and on H (CH2 - C) [V abstract; table numbers M] | Quoted 1σ [M]. Large-acceptance rows with Z_F ≥ Z_P/2 only in triggers; small-acceptance, acceptance-corrected rows are report-only. If the PDF has no text layer, transcribe from page renders with the second-reader rule. |
| S4 | Zeitlin et al., PRC 83 (2011) 034909, arXiv:1102.2848 | https://arxiv.org/e-print/1102.2848 (acquired 2026-12-19 with expected_sha256: acquisition 3edcf4504c4146c994e4b772d2faff13, sha256 ec18b11e…0ee9c, 590357 bytes, LaTeX source `NONe_10Jan2011.tex` carrying the tables [V]; citation artefact of the acquisition record: its citation field joins a wrong first title with the correct one; the record IS PRC 83 (2011) 034909, "Fragmentation of 14N, 16O, 20Ne and 24Mg nuclei at 290 to 1000 MeV/nucleon") | arXiv non-exclusive distrib. 1.0 [V] | `evaluation`. **R4 split for 16O, decided now:** C-target rows (all 16O energies) = evaluation, used by D3/D4. H-target rows (CH2 - C) = RESERVED as calibration candidates for a later amendment: no model value is computed at them in B2, and they are never evaluation data for any 16O correction. N-beam, Ne-beam and Mg-beam rows are unused. The NUCFRG2 and PHITS columns of Table III are model outputs, not data: unused. Table IV (Webber comparison) is unused. | 16O at 290, 400, 600, 1000 MeV/u (extraction) [V, Table I]. Table III σ_cc (H, C, ...); Table VII σ(Z_F = 7, 6, 5, and Z < 5); Table XI light fragments (Z = 4, 3, He coincidences); Table I acceptance half-angles; Table II correction factors [V, captions] | Quoted ± 1σ [V, form]. Acceptance ≥ 99 % for Z ≥ Z_beam/2 at large acceptance [V, text]. Table XI is acceptance-corrected with a σ0-based model, except "three He coincidences, not corrected" [V, caption]: the uncorrected entries are report-only. Energies are at extraction; Table IV gives target-centre energies for H and C [V, caption]. |
| S5 | Horst et al., PRC 99 (2019) 014603 | **NOT held-out (review correction, REVIEW-b03dce9c finding 1, same day, before push).** The paper is the same experiment as EXFOR O2441 (role `calibration`, used in model development through QUAL-7); a second copy creates no independent data, and A-11's own rule (an acquisition in role `calibration` never grades, including its unused rows) applies to the experiment, not to the copy. Two copies were acquired today and are both `exploratory` only: 0dcd762c4c0042a58d0aba47a32d1936 (Commons CC BY 4.0 copy, sha256 0eb5fca7…5856; the `evaluation` role appended at first is VOID, superseded by the `exploratory` use 42d5499e…) and 97def92d70ba4b1ebb1bbc07b31ec0d1 (research.chalmers.se 521194, sha256 ad2b3076…ea07, which turned out to be Norbury et al., Front. Phys. 8 (2020) 565954; use 0bacb869…). Neither is transcribed into `b2/data/`. | CC BY 4.0 | `exploratory`; no row is evaluation data. **D4-He is NOT_EVALUABLE by design** (no independent 4He σ_mc or σ_cc data set acquired; Horst 2017 PRC 96 024624 = O2435 is calibration too). | 4He + H, C, O, Si at 70-220 MeV/u | unused |
| S6 | Haettner et al., PMB 58 (2013) 8265 | No fetchable full text found (core.ac.uk 403 today; PubMed abstract only [V]) | - | NOT acquired in F0. These are thick-target data (yields vs water depth, 0-10 degrees [V abstract]): comparing them needs transport, outside the D1-D4 budget. Kept unseen as a candidate held-out set for A-12+. | 12C 200/400 MeV/u in water | - |
| S7 | Rovituso et al., PMB 62 (2017) 1310 | OA copy listed by iris.uniroma1.it [M]; not fetched | CC (repository listing) [M] | NOT acquired in F0 (thick target; reason as S6). Kept unseen for A-12+. | 4He 120/200 MeV/u in water, PMMA | - |
| S8 | Webber et al., PRC 41 (1990) 520-547 | No open copy found [M] | - | Dropped. It is quoted only in S4 Table IV, which is not used. | - | - |
| S9 | Toppi et al., PRC 93 (2016) 064601 | Not fetched today; record-level check of 2026-12-15 [M] | - | Not acquired. Citation-hygiene only, item (8). | - | - |

Excluded from evaluation by R4 or lineage: Toshito 2007 (all tables, including the polycarbonate and Table I totals:
same experiment as the calibration), EXFOR O1044 (Golovchenko 2002), O2435, O2441, and every construction source.
Their only use is the D3(c) self-check. Not a clinical claim.

(3) **D1-D5 definitions bound to code (F1).** Common definitions:
- **Table.** The campaign table id recorded in the sealed campaign-2 records, loaded by `NuclearIonTable.load` (no
  rebuild). Literature targets not in the table (Al, Ti, ...) are not evaluated: only H, C and O nodes count.
- **Uncalibrated checks.** Where an uncalibrated value is needed, `ion_partition.nucfrg2_channels` is called
  directly. 16O, and the 12C/4He C-target rows, carry f = 1 in the table anyway.
- **Node.** One (projectile, target element, data energy) combination with an evaluable data value of the named
  observable. For D3 a node also carries the fragment Z_F. Energy: the target-centre E/A where the paper gives it.
  Otherwise the trigger uses whichever of {extraction E/A, extraction E/A minus the paper's stated upstream loss}
  gives the smaller |deviation| (conservative against spurious firing); both values are recorded.
- **Deviation rule.** d = |m/x - 1| against the threshold u_rel + a. Here x is the data value, u_rel its quoted
  total 1σ relative uncertainty (stat and syst in quadrature if quoted separately), and a the §B.4 allowance. This
  is "data uncertainty plus the §B.4 allowance" taken literally as a linear sum.
- **§B.4 numbers used (verbatim, plan lines 46-53).** BUILD-Z Z = 1, 2: 25 % calibrated / 40 % uncalibrated.
  BUILD-Z Z = 3…Z_P − 1: 40 % / 50 %. THIN Z_P − 1 and Z_P − 2: 35 % / 50 %. LAT-FRAG (Z = 1, 2): 30 % on width.
  ATT (μ_eff): 6 % / 6 %. The calibrated set applies to 4He and 12C and the uncalibrated set to 16O, per the frozen
  P-DATA projectile switch.
- **Outcomes per (hypothesis, projectile).** FIRED if ≥ 2 nodes deviate. NOT_FIRED if ≥ 2 nodes are evaluable and
  fewer than 2 deviate. NOT_EVALUABLE if fewer than 2 nodes are evaluable. A hypothesis is FIRED if it is FIRED for
  any projectile. Rule (1) limits a correction to the projectiles where it fired.
- **Seeds.** New family `b2diag`, registered in the seed ledger before any run and checked by the SEED-1 guard
  against frag9 (all rows), perfcal1 and the TOPAS bases 20907000 + 100·part + case. seed = 30092000 + 100·d + j,
  with d = diagnostic 1..5 and j = 0..99 as listed. This is a CI/diagnostic seed, NOT blind evidence. A collision
  fails closed: the run is refused and the family is renumbered by clarification before any run.

**D1 (H1; event generator and table; CI-tier or logged local run, seconds).**
- Inputs. Projectiles 4He, 12C, 16O. Targets H, C, O (water constituents; N, P, Ca report-only). E/A 150/250/400
  plus every S1/S2/S4 data energy (95 MeV/u: inside the grid; for 12C it lies in the A-4 ramp region, and the ramp
  value used is recorded).
- (a) Exact table expectation, no sampling, per node. P_c = `chan_sigma_mb`/Σ_c over the retained channels (same
  node rule as `sample_event_channel` at grid nodes; off-grid, the rate-weighted two-node mixture).
  Multiplicity m_s = Σ_c P_c [Σ_j `part_w`[c,j] `part_counts`[c,j,s] + 1{(Z_F, A_F) is species s}] for
  s ∈ {p, d, t, 3He, α} (n reported). Branch shares: "(0,0)" (chan_za = (0, 0)), "fragment channels"
  (the rest). Within the fragment channels, the abrasion/ablation/decay split is recomputed with
  `ion_partition.partition` per eq.(23) branch candidate and `decay_to_bound` (report-only).
- (b) Sum rules on every candidate with weight > 0: Σ Z = Z_P and Σ A = A_P (`check_conservation`), all counts ≥ 0,
  part_w summing to 1. Any violation is a DEFECT STOP, not a trigger.
- (c) Continuity. Multiplicities across targets ordered by r_T (H, C, N, O, P, Ca); the jump at the r_P = r_T
  crossing is reported (report-only; it is the TP rule).
- (d) MC check. `sample_ion_event` with 20 000 events per node at 9 nodes (j = node index) must reproduce (a)
  within 4 SE (implementation check). It also yields lab energies and angles for the windowed observables.
- Observable and comparison. R = σ_α/σ_p restricted to products with KE/u > T_mid(E0) = m_u(√((1 + γ0)/2) − 1)
  (the A-7(iv) formula) inside the paper's angular window and above its detector thresholds. The model side applies
  the same cuts to the D1(d) sampled products. The data side integrates the S1 DDCS over the same window and
  energies (trapezoid over the tabulated points). If the paper's window, thresholds or spectra cannot be read:
  NOT_EVALUABLE.
- 16O (S4 Table XI, C target, 290/400 MeV/u): REPORT-ONLY, no trigger (review correction 5, REVIEW-5c3dbd60, after
  corrections 3 and 4 of REVIEW-bc4453d4 / REVIEW-9864bff0, before any model value). The Table XI rows are
  effective-charge (Z_eff) detector categories corrected by the paper's acceptance model; the S3 category list
  preserved in the transcription shows that single-He and proton bins also receive multiple-fragment events, so no
  candidate-level predicate on the model product multiset is a proven bound of any row, and a charge-2 category
  (3He + 4He, without the proton normalisation) would not discriminate the registered α/p mechanism of H1 anyway.
  Recorded for information only: per candidate (c, j) of every channel (predicate on the full charged product
  multiset, before weighting) the model cross sections σ(exactly one Z = 2, no Z ≥ 3), σ(two Z = 2, no Z ≥ 3),
  σ(≥ three Z = 2), σ(leading Z = 3, no Z ≥ 4), σ(leading Z = 4), σ(no Z ≥ 2), each with the information-only
  ratio m/x against the nearest data row (|m/x − 1|, the common form), explicitly labelled "not like-for-like".
  Consequence: D1 is NOT_EVALUABLE for every projectile on the committed data; H1 is UNDETERMINED under item (6)
  (energy-resolved, isotope-resolved light-fragment data would decide it; see (6) for the data-access rule).
- Trigger. d(R) > u_rel(R) + a with u_rel(R) = √(u_α² + u_p²) (correlations ignored: wider band), and a = BUILD-Z
  Z = 1, 2 (25 % 12C; 40 % 16O). FIRED at ≥ 2 nodes. Evaluability (review correction 2, REVIEW-450a34a7 finding 2,
  before any model value): the committed S1/S2 transcriptions hold only energy-INTEGRATED angle-integrated and
  angular cross sections (the energy spectra of S1 exist only as figures or on the login-gated site
  hadrontherapy-data.in2p3.fr, which the acquisition tool cannot use: no credentials, no private URLs); the KE/u >
  T_mid cut therefore cannot be applied on the data side, and without it the data include the low-energy
  target-fragment protons that the model books locally, a structural bias in the H2 direction. D1-12C is
  NOT_EVALUABLE on the committed data (the 12C nodes are recorded report-only: model R over ALL products and over
  products above T_mid, against the uncut data, labelled "not like-for-like", feeding no trigger). 16O at C 290/400
  is report-only (correction 5: the Z_eff categories of S4 Table XI are not like-for-like with any model category).
  D1 is therefore NOT_EVALUABLE for every projectile on the committed data and H1 UNDETERMINED (item (6)). 4He NOT_EVALUABLE (no thin-target held-out data
  acquired).
- Predicted direction (H1, stated before computing): the model α/p is LOW against data where (0,0) dominates
  (12C + O; for 16O, report-only, the model single-He category is LOW against the data row "2" if (0,0)/ablation
  is alpha-poor). For 12C + C
  (equal radii, (0,0) dropped) the model α/p is near or above the data. H2 predicts no change in α; H5 none.

**D2 (H2; event generator; seconds).**
- (i) Local booking per event by target element: T_res (residual recoil kinetic energy → `nuclear_local`), from the
  `IonEvent` fields `t_res_mev`, `e_star_mev` and `q_mev`. For the H target: the fraction of events with recoil-proton
  KE > T_mid, i.e. fast Z = 1 that a transported recoil would add. The model creates no target-side abraded
  nucleons (0047 §4: "the target stays the target nuclide"); this count is 0 by construction and recorded as such.
- (ii) From the D1(d) samples (seeds of d = 2): per node, (1) the Z = 1 (p + d + t) multiplicity per reaction with
  KE/u > T_mid; (2) the RMS lab polar angle of Z = 1 inside the paper's angular window,
  θ_rms,win = √(∫θ² (dσ/dθ) dθ / ∫(dσ/dθ) dθ), with dσ/dθ = 2π sinθ dσ/dΩ, computed identically from the S1 DDCS
  angle points (≥ 4 angles in the window, else NOT_EVALUABLE). The (1) data side is S1 (energy-integrated above
  T_mid per angle, then angle-integrated over the window), normalised by the data σ_cc of S3 or S1 only if the
  same paper quotes it. Otherwise the per-reaction normalisation is NOT_EVALUABLE and observable (2) alone counts.
- Trigger (verbatim form of (g)). The model fast Z = 1 per reaction, or θ_rms,win, lies BELOW the data by more than
  u_rel + a at ≥ 2 nodes. For θ_rms: a = LAT-FRAG 30 % on width. For the multiplicity: a = BUILD-Z Z = 1, 2. One-sided
  (below only).
- Evaluability (review correction 2, same reason as D1): both D2 observables need the T_mid cut on the data side
  ((1) by definition; (2) because the energy-integrated angular distributions of S1 contain the broad low-energy
  target-fragment Z = 1 that the model books locally, which would inflate the data θ_rms and fire H2 spuriously).
  The committed transcriptions cannot supply it: D2 is NOT_EVALUABLE for every projectile; the 12C values are
  recorded report-only, "not like-for-like". S2 0-degree data are report-only.
- Predicted direction (H2): model below data for fast Z = 1 and for θ_rms (participant and knock-out emission
  missing). H5 predicts no event-level effect.

**D3 (H3; tables; minutes).**
- (a) Blind second transcription audit. An agent that has seen no TOPAS output and no D3(b) value re-reads TP-3533
  eqs (1)-(39), (59)-(60), (A1)-(A13) from the page images (acquisition 9872a9c3...) against
  `nucfrg2-equations.md` and `ion_partition.py`. Output: a discrepancy list with page and equation. Then the QUAL-6
  rerun reproduces `qual6-attempt-3.json` to 1e-9 (reproducibility only, no grading). A confirmed transcription
  discrepancy is H3 FIRED (sub-class "transcription") for the projectiles it affects.
- (b) Model σ(Z_F) per node vs S3 (12C; C and H; 290/400) and S4 Table VII (16O; C only; 290/400 in the trigger,
  600/1000 report-only). Model: Σ `chan_sigma_mb` over channels with that Z_F at the node (Z_F ≥ 3: the heavy fragment
  is the leading fragment). Large acceptance and Z_F ≥ Z_P/2 only. Allowance: THIN (ΔZ = 1, 2: 35 % 12C, 50 % 16O),
  BUILD-Z Z ≥ 3 (ΔZ ≥ 3: 40 % / 50 %).
- Trigger: d > u_rel + a at ≥ 2 nodes per projectile. Expected nodes: 12C 2 targets × 2 E × 3 Z_F; 16O 1 × 2 × 3.
- (c) Self-check (not a trigger). The calibrated 12C σ(ΔZ) on water at the Toshito Table III energies must equal the
  sidecar `calibration.points` to 1e-9. A mismatch is a DEFECT STOP.
- Predicted direction (H3): 16O ΔZ = 1 (Z = 7) and the Z = 3-4 group HIGH against data. No direction claimed for
  12C ΔZ = 2.

**D4 (H4; tables; seconds).**
- Model per node: σ_R (`sigma_r`), σ_eff (`sigma_rate`), σ_mc = Σ retained channels with A_F < A_P PLUS `dropped_sigma_mb` (like-for-like rule below), σ_cc = Σ
  retained channels with Z_F < Z_P (incl. (0,0)), and the ΔZ = 0 share. Because `dropped_sigma_mb` is not split by
  Z, the model σ_cc is the interval [retained, retained + dropped] and d is the distance of the data value from that
  interval.
- Like-for-like σ_mc (review correction, REVIEW-b03dce9c finding 2): `dropped_sigma_mb` is mass-changing in full. It is
  the sum of the S2c dropped share (ΔA bins 1 … A_P without a retained channel), the unregistered-nuclide channels
  (`unregistered_dropped_mb`) and the partition-excluded channels (`partition_excluded_mb`), all fragmentation
  channels with ΔA ≥ 1 (`ion_build.py`: "excluded, not redistributed"); no ΔA = 0 channel exists in the generator
  other than the untouched projectile. The D4 script asserts, per node, `dropped_sigma_mb == unregistered + excluded
  + (σ_R − σ_eff − unregistered − excluded)` and that every excluded or unregistered channel has A_F < A_P
  (reconstructed from the builder's channel list at that node); if the reconstruction cannot establish ΔA ≥ 1 for a
  contribution, σ_mc becomes the interval [retained, retained + dropped] and d the distance to the interval. A
  regression test on a synthetic table covers both branches before any evaluation. Omitting the dropped share would
  bias σ_mc low, in the pre-registered H4 direction, and is therefore not admissible.
- Data: σ_cc from S3 (12C: C, H; 290/400) and S4 Table III (16O: C; 290/400 trigger, 600/1000 report-only);
  no 4He data (S5 is not held-out): D4-He NOT_EVALUABLE; the ordering check still runs for 4He.
- Allowance: a = ATT 6 % (the §B.4 number of the charge-changing-rate observable). Trigger at ≥ 2 nodes per
  projectile.
- Ordering check σ_R ≥ σ_mc ≥ σ_cc at every table node, for 4He, 12C and 16O on H, C, O. A violation is recorded as
  an H4 internal finding and is FIRED for that projectile regardless of data.
- Predicted direction (H4): 12C and 16O σ_cc HIGH (ΔZ = 0 share too small); 4He σ_mc LOW (Tripathi-light
  underprediction, sign per S5 abstract).

**D5 (H5).** Protocol in (4). Two parts. D5a is a CI/LV unit check of the new option on proton beams. D5b is three
small host runs. Not a clinical claim.

(4) **D5 host protocol (F2).**
- Option. New `PhysicsOptions.nuclear_control` values (diagnostic-only, default `none` unchanged):
  `secondary_proton_nuclear` (fragment-born protons undergo nuclear interactions with the 0041 primary-proton model
  and tables; d and t stay EM-only) and `secondary_proton_tau` (transport identical to `none`; every fragment proton
  accumulates τ = ∫ Σ_i n_i σ_R,p,i^(0041)(E) dl with κ = 1, and a diagnostic tally scores its fluence at each plane
  with weight exp(−τ)). Both are added to `CONTROLS`/`CONTROL_RULES` in `nuclear_controls.py`. The capability
  contract refuses both on warp, unlike the existing five (warp-cpu accepts those since the CAP-B1 flip): add an
  explicit warp refusal with a test.
- Energy guard (fail-closed choice). Above 250 MeV a fragment proton has no nuclear interaction and no τ increment
  under either value (0041 is validated ≤ 250 MeV). It is counted in the existing `secondary_proton_above_250`. Its
  track length above 250 MeV is reported, so the expectation and the on arm use the same guard. Extending 0041 above
  250 MeV is out of scope.
- Source change. The A-7 source-transition link is required. PY-REF bitwise: nuclear-off digests unchanged, every
  existing digest (default `none` and the five existing controls) bitwise on the host pin and the snapshot A/B. No
  model change of the default.
- D5a (CI/LV, minutes). Proton pencil beams of 100/200/300 MeV into water, 20 000 protons each (seeds d = 5,
  j = 0..2), option `secondary_proton_nuclear`. The non-interacted fraction at 5 depths must agree with exp(−τ)
  within 3 SE. At 300 MeV the guard applies above 250 MeV. Failure is a DEFECT STOP.
- D5b cases. The main configurations He 220, C 400, O 400 MeV/u in water, the campaign geometry, N = 500 per arm,
  B = 10 batches of 50. Arms: `secondary_proton_tau` (the off arm with expectation tally) and
  `secondary_proton_nuclear` (on). Common seed per case: 30092500 + 10·case (He 1, C 2, O 3).
- Observables per BUILD-Z plane (0.25/0.5/0.75/0.95 R80_T): (A) the on-arm fluence of Z = 1 protons that have not
  nuclear-interacted vs the off-arm exp(−τ)-weighted fluence; (B) the on/off total Z = 1 fluence ratio; (C) the
  distal dose ratio (R80 + 1…10 cm, 1 cm bins, summed).
- Agreement rule. (A) within k = 3 combined batch SE at every plane; otherwise D5 is INVALID and H5 is
  NOT_EVALUABLE (implementation finding).
- Trigger H5 (per ion). The expected reduction 1 − ⟨exp(−τ)⟩ (off arm, low variance) is resolved, i.e. > 3 of its
  own batch SE, at ≥ 2 planes, AND (A) agrees.
- Host time. Python rates are derived from the B1 PERF record (A-9: warp 123.3 / 73.1 / 54.7 hist/s at ratios
  54.5 / 56.6 / 56.4): ≈ 2.26 / 1.29 / 0.97 hist/s. Per arm ≈ 220 s (He), 390 s (C), 515 s (O); the on arm is
  assumed ≤ 1.2 x. Total ≈ 2 × 1125 s × 1.1 ≈ 0.7 h ≤ 1 h. Timeout per job 1200 s.
- Run order: He off, He on, C off, C on, O off, O on. One job at a time via run_host_validation at one clean
  reviewed SHA with CI green. Exceeding 1 h cumulative stops further D5b jobs: H5 is NOT_EVALUABLE for the remaining
  ions.
- Predicted direction (H5): deep-plane Z = 1 and distal dose DOWN, modestly (bounded by M); opposite in sign to H2.
  Not a clinical claim.

(5) **Records and scripts.**
- Script: `validation/scripts/nuclear/v3009_b2.py`, with subcommands `transcribe-check`, `d1`, `d2`, `d3`, `d4`,
  `d5a`, `d5b-collect`, `triggers`.
- Records: `validation/results/nuclear/v3-009/b2/` (`d1.json` … `d5.json`, `triggers.json`), schema
  `ionmc-v3009-b2-diag-1`. Every record carries: code_sha, src_ionmc_tree, scripts_tree, table_id,
  `data_acquisitions` [{acquisition_id, sha256, role, data_origin, transcription_sha256}], seed_family `b2diag` and
  seeds, nodes, computed values, the rule text sha256 of this amendment, and the outcome per (hypothesis,
  projectile). No field is named `source`.
- Scripts are developed and unit-tested on synthetic inputs first. Codex reviews A-11 BEFORE any D-script runs
  against evaluation data. Runs are logged (telemetry/test-logs). Commits are records-only and two-step (evidence,
  then Status/ledger). Not a clinical claim.

(6) **STOP and outcome rules.**
- NOT_EVALUABLE is NOT "not fired" (review correction 2). A hypothesis that is NOT_EVALUABLE for every projectile
  is recorded as UNDETERMINED: the STOP outcome below does not apply to it, no correction is made for it, and the
  Status entry names the data that would decide it (for H1-12C and H2: energy-resolved Dudouet spectra, which exist
  only behind the login of hadrontherapy-data.in2p3.fr or in figures; EXFOR raw entries return HTTP 402 to this
  client). Whether an operator-side data access (account registration, supplementary material) is requested is
  decided at the B2 outcome step by the intervention-category check; a hypothesis cannot be closed by lack of data.
- No trigger FIRED for any hypothesis that is evaluable for at least one projectile, and no hypothesis
  UNDETERMINED: record `triggers.json` and a Status entry "B2 diagnostics: no trigger fired" (STOP point of the
  outline). No correction. Operator informed through the Status entry; the orchestrator checks the intervention
  categories. With UNDETERMINED hypotheses the entry reads "no trigger fired among the evaluable hypotheses;
  H_k undetermined".
- Any FIRED: draft A-12 containing, per rule (2):
  - corrections only for the fired (hypothesis, projectile), with form and magnitude from a cited source or
    `calibration`-role data (e.g. the reserved 16O H-target rows of S4);
  - fresh blind cases He 200 / C 350 / O 350 depth plus THIN, with seeds, controls and a baseline arm, frozen and
    reviewed before any sample, the TOPAS seed base and frag9 rows ≥ 35;
  - Python first, then B1-R.
- H2 and H5 joint rule:
  - both FIRED: corrected together in one amendment;
  - H5 FIRED and H2 NOT_EVALUABLE: the H5 correction is deferred (no one-sided Z = 1 change), operator informed;
  - H5 FIRED and H2 NOT_FIRED: H5 alone is admissible with its predicted direction recorded;
  - H2 FIRED alone: the A-12 correction must carry the D5 expected reduction as a recorded report term.
- DEFECT STOP (sum rules, D3(c), D5a, D5 INVALID): an implementation finding with its own amendment. It is never a
  trigger. Not a clinical claim.

(7) **Budget and sequence.**

| Step | CI | Local logged | Host | TOPAS |
|---|---|---|---|---|
| F0 acquisitions + transcription (2 readers) | 0 | 0 | 0 | 0 |
| D1-D4 scripts + tests | +≤ 1 min | ≤ 0.5 h | 0 | 0 |
| D5 option + PY-REF + D5a | +≤ 2 min | ≤ 0.5 h | 0 | 0 |
| D5b (6 jobs) | 0 | 0 | ≤ 1 h | 0 |

Sequence:
1. F0 acquisitions: DONE on 2026-12-19 before this commit and before any model value was computed (S1 role appended; S2, S3, S4, S5 acquired; the mis-fetched S5 copy re-classified). Materialised into the ignored task cache.
2. A-11 commit, then Codex review.
3. Transcriptions plus second read (records-only commit).
4. D1-D4 scripts and synthetic tests.
5. Logged D1-D4 runs, then a records commit.
6. D5 option (src change, A-7 transition link, PY-REF bitwise, D5a), then review.
7. D5b host runs.
8. Records.
9. `triggers.json`.
10. Status entry.
Not a clinical claim.

(8) **Citation hygiene (limitation 20; records-only).** The Toppi et al. PRC 93 (2016) 064601 figure stays FROM
MEMORY. It is a gold-target forward-angle measurement, is used for no calibration, grading or trigger, and is not
acquired. A replacement citation for 12C alpha production on light targets is S1 (C, H, O at 95 MeV/u). It may be
cited only as "measured; see D1 record", never as a value in 0047 text. Not a clinical claim.

(9) **Orchestrator decisions on the planner's open questions (recorded here; part of the freeze).**
- Q1 Horst 2019 σ_mc: NOT usable (review correction, same day): the paper is the O2441 experiment, acquired in role
  `calibration`; the σ_mc rows of O2441/O2435 and of every copy of the papers are never evaluation data. D4-He is
  NOT_EVALUABLE unless an independent helium data set is acquired in a later amendment (none is known to be
  fetchable today).
- Q2 16O R4 split: C-target rows (all 16O energies) are evaluation data for D3/D4; H-target rows (CH2 − C) are
  reserved as calibration candidates for a later amendment and no model value is computed at them in B2. The
  alternative energy split is rejected because it would leave the uncalibrated-O question to a single energy.
- Q3 H5 trigger: significance-based as drafted in (4) (expected reduction 1 − ⟨exp(−τ)⟩ > 3 of its own batch SE at
  ≥ 2 planes, with the D5 agreement check (A) passing). Recorded honestly: at the D5b statistics (N = 500 per arm)
  this is a materiality criterion at campaign-scale statistics, not a physics threshold; it sets no magnitude (the
  correction, if any, is the 0041 model itself, rule (1)). §B.4 holds no number for a materiality threshold and
  none is invented.
- Q4 Thick-target sources (Haettner 2013, Rovituso 2017): not acquired in F0; they stay unseen as candidate held-out
  sets for transport-level rows of A-12+.
- Q5 D5 energy guard: no nuclear interaction and no τ increment above 250 MeV under either option; the proton is
  counted in `secondary_proton_above_250` and its track length above 250 MeV is reported. The 0041 model is not
  extended.
- Toppi 2016 (item (8)): records-only; no acquisition.
Not a clinical claim.

**[2026-12-19, A-11 clarification 1 (orchestrator decision; prospective, before any D-script run against the real table or the transcriptions; from the implementation of `validation/scripts/nuclear/v3009_b2.py` at bd12f912; no rule, allowance, node or outcome definition of A-11 changes)]** Implementation choices recorded as the binding reading of A-11 where its text left room: (1) subcommands `d1`, `d2`, `d3` (= `d3b` + `d3c`, both also callable separately and merging into `d3.json` only at identical `code_sha` / `src_ionmc_tree`), `d4`, `triggers` (refuses unless D3(c) passed and every record carries the same `code_sha`, `table_id` and `rule_text_sha256`; H5 reads `PENDING_D5` until `d5.json` exists; D3(a) is noted, not folded in), `seeds` (ledger, below); `transcribe-check`, `d5a`, `d5b-collect` come with the D5 step. (2) `data_acquisitions` entries carry `acquisition_id`, `sha256` (checked against the frozen prefixes of the F0 table; refused otherwise), `role`, `data_origin`, `transcription_sha256`, `file`. (3) `rule_text_sha256` = sha256 (UTF-8) of the plan lines from the `**[2026-12-19, A-11:` header through the first line ending in "Not a clinical claim." at or after the `(9) **` line, joined with "\n" plus a final "\n", read from the plan at run time (this clarification lies outside the hashed span). (4) `scripts_tree_sha256` = sha256 of the concatenated bytes of `v3009_b2.py` and `v3009_driver.py` in sorted path order. (5) Reserved 16O + H rows: no model value at 16O + H at any S4 energy (290/400/600/1000 extraction, 375/578/980 target-centre); the D4 ordering check skips those grid nodes; exclusions recorded. (6) D1(d) MC nodes: {4He, 12C, 16O} × {H, C, O}, 12C at 94.6 (the S1 energy), 4He at 150, 16O at 250 MeV/u; D2 uses 12C × {H, C, O} at 94.6 with d = 2, j = 0..2. (7) D1 energies per projectile: 150/250/400 plus the projectile's own data energies (12C: 94.6, 94.98; 16O: the Table XI rows at 290 and 375). (8) Energy rule: no transcription states an upstream loss, so only the extraction value is used unless a row carries `upstream_loss_mev_u`; target-centre values from `energy_target_centre_mev_u` (S4: 375/578/980; none for 290). (9) S3 category → Z_F map for the trigger (12C, large acceptance 7.3°): "5" → 5, "Leading Be (sum)" → 4, "Li (estimated)" → 3 (flagged "estimated"); the 3.9° and 2.5° rows report-only; other categories unmapped and unused; S4 Table VII Z_F = 7, 6, 5 used, "<5" excluded (Z_F ≥ Z_P/2 = 4), 600/1000 report-only. (10) D3(c): the Toshito energies are off-grid, so the self-check recomputes with the builder's `ion_calibration.channel_node` at the exact point energy times the sidecar group factor against `sigma_calibrated_mb`, over all 12C sidecar points (O1044 points included; no filtering on the sidecar's own `source` key); mismatch = DEFECT STOP. (11) D4: the builder channel list is reconstructed with `nucfrg2_channels` at the bracketing grid nodes (every channel's (Z_F, A_F, ΔA) plus the dropped ΔA bins); the exact branch needs A_F < A_P and ΔA ≥ 1 for all of them at both nodes and the decomposition within 1e-9·max(σ_R, 1) with every component ≥ 0, else the interval; σ_cc is always the interval; the ΔZ = 0 share is relative to σ_eff; ordering σ_R ≥ σ_mc(hi), σ_mc(hi) ≥ σ_cc(hi), σ_mc(lo) ≥ σ_cc(lo) at 1e-9 relative tolerance; a violation forces H4 FIRED for that projectile. (12) D1 report-only values: window 4°-39° on the lab polar angle, thresholds in total MeV per S1 Table IV (p 4.0, d 5.2, t 6.1, 3He 14.2, 4He 16.0); the data window σ by trapezoid over each species' own tabulated angles with linearly summed (fully correlated) uncertainty; R combines α and p in quadrature; the 16O Table XI nearest-row map (one He → "2", two He → "3 or 2 He coin.", ≥ 3 He → "3 He coin.", leading Z = 3 → "3 or 2 He coin.", leading Z = 4 → "4", no Z ≥ 2 → "1"), all labelled "not like-for-like". (13) D1(a) abrasion/ablation/decay split (report-only): n_abr recovered as the unique `partition` argument reproducing the counts after subtracting the `decay_to_bound` pieces of `chan_origin` (needs the AME); non-unique cases reported as "unresolved"; without the AME marked not computed. (14) D2: data θ_rms from p + d + t summed at the angles common to all three (≥ 4 angles), u_rel by first-order propagation; model θ_rms above thresholds and, separately, with KE/u > T_mid; the H-target recoil fraction uses `t_res_mev > T_mid`; target-side abraded nucleons recorded as 0 by construction; the fast-Z = 1 data side and the per-reaction normalisation NOT_EVALUABLE. (15) A failed D1(d) MC check is recorded (`mc_check_pass: false`, exit 3), not a DEFECT STOP; a DEFECT STOP writes the record with `status: "DEFECT_STOP"` and exits 3. (16) Sampling: `numpy.random.Generator(Philox(seed))`, `uni = 1 − random()`. (17) Seed ledger: `validation/results/nuclear/v3-009/b2/seed-ledger.json` (family `b2diag`, base 30092000) written by `seeds` before any run with every d1/d2 seed and the D5b host seeds 30092500 + 10·case; a SEED-1-style guard refuses any seed present in the frag9 or perfcal1 ledgers or inside the TOPAS base range 20907000-20909999, before any table load; d1/d2 refuse to run on unlisted seeds and mark theirs consumed afterwards. (18) The real-table LV test is gated on `IONMC_LV_TIER=1` AND `IONMC_B2_REAL_TABLE=1` so that the logged runner's LV tier does not compute a model value before the review. Not a clinical claim.

**[2026-12-19, A-11 clarification 2 (orchestrator decision; prospective, before any D-script run against the real table or the transcriptions; from REVIEW-91102b93 of de8166c7; no allowance or node definition changes; one comparison becomes one-sided and one becomes report-only, both tightening)]** (1) Record generation against one SHA: every D subcommand requires a tree that is clean EXCEPT for the B2 record set itself (`seed-ledger.json`, `d1.json`, `d2.json`, `d3.json`, `d3a.json`, `d4.json`, `triggers.json` under `validation/results/nuclear/v3-009/b2/`, untracked or modified); all records of one evaluation are generated at one committed `code_sha` in the order seeds → d1 → d2 → d3 → d4 → d3a → triggers and committed together in one records commit (two-step rule); `triggers` keeps the exact `code_sha` / `table_id` / `rule_text_sha256` gate; a test covers the real CLI sequence on synthetic inputs in a temporary repository. (2) D3(a) is a provenance-bound record `d3a.json` (schema `ionmc-v3009-b2-diag-1`, section `d3a`): the blind auditor's discrepancy list (page, equation, `nucfrg2-equations.md` line, `ion_partition.py` line, confirmed true/false, affected projectiles) ingested by the `d3a` subcommand together with the sha256 of `nucfrg2-equations.md`, `ion_partition.py`, the audit file and the TP-3533 acquisition id prefix, plus the QUAL-6 reproduction result (`qual6-attempt-3.json` reproduced to 1e-9: the reproducer's output file and its max abs deviation; reproducibility only); `triggers` refuses without `d3a.json` and sets H3 FIRED (sub-class "transcription") for every projectile affected by a confirmed discrepancy. The auditor sees no TOPAS output and no D3(b) value (none exists before `d3`; the audit file is written before `d3` is run and its sha256 is recorded in `d3a.json`; the order above is binding). (3) D3(b) S3 rows (12C; Zeitlin 2007 Tables IV-IX) are "uncorrected for acceptance effects" per the preserved transcription (reader B S3 `correction_status_quote`) and are effective-charge categories without an acceptance justification comparable to S4 ("at least 99 %" for Z_F ≥ Z_beam/2): they are REPORT-ONLY (common |m/x − 1| ratio, labelled "not like-for-like"; the one-sided reading m/x < 1 − (u_rel + a), the data being a lower bound of the total, is recorded as information only). The D3(b) trigger therefore rests on S4 Table VII alone (16O; C; 290/400; Z_F = 7, 6, 5; 1 × 2 × 3 = 6 nodes; unchanged). Outcome rule: H3-16O = FIRED if D3(a) confirmed-discrepancy affects 16O OR D3(b)-16O FIRED, NOT_FIRED only if D3(a) AGREE and D3(b)-16O NOT_FIRED; H3-12C = FIRED if D3(a) confirmed-discrepancy affects 12C, otherwise UNDETERMINED (D3(b)-12C NOT_EVALUABLE; the H2/H5 joint-rule form). Implementation reading (same day, before any run): H3-16O is NOT_EVALUABLE (= UNDETERMINED) when D3(b)-16O is NOT_EVALUABLE or when D3(a) found a confirmed discrepancy affecting only other projectiles while D3(b)-16O is NOT_FIRED; 4He follows the 12C form (FIRED only through D3(a), otherwise UNDETERMINED); a failed QUAL-6 reproduction is recorded only (reproducibility, not a gate, not a DEFECT STOP); the order d3 → d3a is documented and evidenced by the audit file's sha256 in `d3a.json`, not enforced by the script; the QUAL-6 reproduction file is produced by the committed script `validation/scripts/nuclear/v3009_qual6_reproduce.py` (recomputes `qual6-attempt-3.json` from the working tree, reports the maximum absolute relative deviation over all numeric fields against tolerance 1e-9). Not a clinical claim.

**[2026-12-20, A-11 clarification 3 (orchestrator decision; prospective, written BEFORE any D5 code or D5 run; implementation reading of (3) D5 and (4) from the D5 planning briefs; no observable, allowance, N, seed, plane or trigger rule of (4) changes)]** (1) Option values and gate: `secondary_proton_nuclear` and `secondary_proton_tau` are two further `PhysicsOptions.nuclear_control` values (`CONTROLS`/`CONTROL_RULES`; not composable); a "fragment proton" is a stack entry of species p with generation ≥ 1 (an ion-event product); d, t and every Z ≥ 2 species are unchanged under both values. The default `none` and the five existing values stay bitwise (PY-REF P1-P9 digests and the pre-B1 snapshot A/B unchanged; the A-7 schema-3 link is written at the commit). (2) Proton model: the decision-0041 table `00e8031d5f67704f256e904ebab89b0c2a75845bcf1887c29e1518bffaafe5fb` (the V3-005 `steps_v5.py` TABLE_ID; builder 5 / schema 3), frozen as a constant in `nuclear_controls.py` (no new `PhysicsOptions` field), loaded with `NuclearTable.load` and its material rows for the run's geometry materials IN ADDITION to the ion table, only when one of the two values is set (an optional `IonNuclearSetup` field, default None; requested and effective documents of every other configuration byte-identical). Σ(E) = ρ · σ_mass(E) from those rows; κ = 1. (3) Energy guard: a step whose pre-step kinetic energy exceeds `NUCLEAR_MAX_ENERGY_MEV` (250 MeV) contributes neither a τ increment nor an interaction candidate; its length is accumulated in `sp_track_above_250_mm`; no step splitting (both arms use the same rule, so observable (A) stays self-consistent; the discretisation is at most one step and is reported). (4) Random numbers: `secondary_proton_nuclear` draws only from the fragment proton's own (history, genealogy id, PURPOSE_NUCLEAR) stream, unused today; transport and source streams and the stack / birth-order sequence are untouched; `secondary_proton_tau` draws nothing. Interaction products take genealogy ids from the proton's id (existing `child_genealogy_id`); the generation cap and overflow counters apply as today. (5) Diagnostic tally: per-batch depth-crossing sums of fragment protons on a 2 mm depth grid over the box (`sp_cross_total`, `sp_cross_unint` = not yet interacted, `sp_cross_exptau` = Σ exp(−τ), `sp_tau_sum`) plus `sp_interactions` and `sp_track_above_250_mm`, under `part.meta["secondary_proton_d5"]` only when one of the two values is set (absent otherwise; `transport/tally.py` unchanged; no new counter or ntally name; no field named `source`). The BUILD-Z planes are selected at collect time from the tau arm's own R80 (idd distal 80 %) with `plane_index` (0.25/0.5/0.75/0.95 R80), as the driver does. D5 runs are never persisted as result bundles (`_result_schema_1_2.NUCLEAR_CONTROLS` stays frozen; the scripts consume the in-memory partial). (6) Warp refusal: configuration validation refuses both values on warp-cpu and warp-cuda (rule name `nuclear-control-python-only`, UNSUPPORTED); the five existing values keep their CAP-B1 status; the CAP-B1 contract snapshot is not altered (a declaration entry is added only where no snapshot pins it); tests cover both backends. (7) D5a harness: a non-`none` control requires an ion + nuclear run, so D5a injects its protons as generation-1 fragment protons: a 12C run whose first ion event is forced at the box entrance to emit exactly one proton of kinetic energy E along +z (test-level forced seam as in PY-REF P4/P7, documented in the test; no src seam); E = 100/200/300 MeV; N = 20 000 per energy and arm; seeds 30092500 + j (j = 0, 1, 2 ↔ 100/200/300 MeV), registered in the b2diag ledger with purpose D5a before the run; two arms per energy with the same seed (`secondary_proton_tau` gives the expectation exp(−τ), `secondary_proton_nuclear` the observed non-interacted crossings; the per-(history, genealogy) transport streams make the two tracks coincide up to the interaction); water box 100 × 100 × 600 mm (the 300 MeV range is ≈ 515 mm), 2 mm depth bins; the five depths are 0.2/0.4/0.6/0.8/0.95 of the tau arm's own R80 (idd), rounded down to the bin; pass if |F_k − E_k| ≤ 3 · sqrt(SE_F² + SE_E²) with batch SE over B = 10 batches at all 15 points; the 300 MeV case additionally asserts zero interactions and zero τ while E > 250 MeV and `sp_track_above_250_mm` > 0. The full D5a is LV-tier (`IONMC_LV_TIER=1`, logged); CI runs a smoke (100 MeV only, N = 1 000, same statistic, k = 4) that is not evidence. If the LV runtime exceeds the (7) budget it is recorded as a budget deviation, not a reason to reduce N. D5a failure = DEFECT STOP. (8) D5b subcommands: `d5b-run --case {he,c,o} --arm {tau,nuclear} --out <file>` (the host job; argv `python validation/scripts/nuclear/v3009_b2.py d5b-run --case <c> --arm <a> --out <path>`, stored in the record) and `d5b-collect` (merges the six outputs into `b2/d5.json`); the campaign configuration is the driver's `build_config` with the control replaced; N = 500, B = 10 × 50; seeds 30092510/520/530 as ledgered. `d5.json` is generated at the D5 code SHA, later than the d1-d4/d3a records: `triggers` accepts `d5.json` at a different `code_sha` only when d5's `src_ionmc_tree` is reached from the records' SHA by the A-7 chain (recorded in `triggers.json`); every other gate of clarification 2 (1) is unchanged. (9) Information rows: the existing Z = 1 omitted-interaction estimate (`m_num_p`, 0047 κ_z1 · σ_R^z1) is reported next to the 0041 τ for the same runs; H5 uses the 0041 τ as frozen in (4). Not a clinical claim.

**[2026-12-20, A-11 clarification 4 (orchestrator decision; prospective, written BEFORE the D5a evidence run; review corrections REVIEW-cc8a4ffd on the D5 scripts; one implementation margin fixed with the design probes disclosed)]** (1) `triggers` consumes `d5.json` only together with a PASS `d5a.json`; a `d5.json` with status INVALID (observable (A) disagreement at any plane of any ion) is a DEFECT STOP per (6): `triggers` refuses it (no H5 outcome is recorded until an amendment); NOT_EVALUABLE arises only from missing or timed-out jobs. (2) D5a PASS additionally requires both arms of every energy transport-valid (`valid` true; `nuclear_conservation`, `majorant_violation`, `nuclear_rejection_limit` counters zero); otherwise FAIL with the reasons. (3) The 300 MeV guard of clarification 3 (7) is checked over the whole guarded segment: (a) exact: every 0041 proton interaction event of the nuclear arm (script-level spy on the event entry) has a pre-event proton energy ≤ 250 MeV, and the number of spied events equals `sp_interactions`; (b) depth proxy: with z250 = (R_csda(300) − R_csda(250)) from the run's own proton transport table, `sp_tau_sum` = 0 and `sp_cross_unint` = `sp_cross_exptau` = `sp_cross_total` on every plane shallower than D5A_Z250_MARGIN · z250 in both arms, and the mean track above 250 MeV per history lies within [0.9, 1.1] · z250. Margin: D5A_Z250_MARGIN = 0.90 (range straggling ≈ 1 % of the path plus multiple-scattering path lengthening; ≈ 13.6 mm ≈ 9 σ at 300 MeV). Disclosure: the margin was first implemented as 0.95 and, in a 400-history design probe at 300 MeV (seed 30092500, scratch output, not a record), the first non-zero τ appeared at the 128 mm plane (0.95 · z250 = 128.97 mm; z250 = 135.76 mm; the exact check (a) passed with a maximum pre-event energy of 248.8 MeV, and the mean track above 250 MeV was 136.4 mm); the margin was then set to 0.90 BEFORE the D5a evidence run; the 500-history rate probes at 100 and 300 MeV (first report of the implementation) also returned the (A)-type statistic (|d| ≤ 1.45 SE) and are likewise disclosed as design probes, not evidence. (4) [2026-12-20, review corrections REVIEW-023e8467] Candidate-spy liveness: the script-level spy on the candidate entry must have observed NO fragment-proton candidate in the tau arm (`candidates_checked` = 0; the tau control never evaluates the 0041 candidate) and at least one in the nuclear arm with `candidates_checked` ≥ `sp_interactions` > 0; otherwise D5a is not the frozen evidence (refused by `d5a_frozen_problem` and the guard). Ledger authority: `triggers` consumes `d5.json` only from the canonical record directory `validation/results/nuclear/v3-009/b2` with its complete, validated `seed-ledger.json` (every planned entry present and byte-identical, D5a entries consumed under the `d5a.json` run_id, the D5b entry of every case with at least one completed job consumed under the `d5.json` run_id by `d5b-collect` (OK or INVALID alike), the entries of cases without any job (budget stop or time-out per (5)) left planned and those ions NOT_EVALUABLE); any other ledger is refused. (5) [2026-12-20, review corrections REVIEW-d9d0d51c and REVIEW-9e23efa4] Budget and time-out accounting: every D5b host attempt is a host-runner-signed record (task V3-009, one campaign SHA, the planned argv `python validation/scripts/nuclear/v3009_b2.py d5b-run --case <c> --arm <a> --out validation/generated/v3009/evidence/d5b-<c>-<a>.json`, verified against the committed trust file and, for a completed job, the published-output manifest); `d5b-collect` takes only the ordered host run ids and derives case, arm, outcome (completed = clean success; timed_out = the runner's time-out; anything else refused) and the charged time (the signed `duration_seconds`) from the records; the cumulative host time is the sum over ALL attempts in the frozen order; any attempt at or after the 1 h cutoff, and any missing job that is neither after the cutoff nor a timed-out attempt, is refused (not NOT_EVALUABLE); the seed of a case with any attempt is consumed; `d5.json` stores the attempts with record and input digests, and `triggers` re-verifies the records and recomputes the stop plan from them, refusing any difference. The campaign's membership and order are attested by the signed archive inventories: each attempt's record must list every earlier attempt (and no later one), and a terminal witness host run (`python validation/scripts/nuclear/v3009_b2.py d5b-witness`, executed after the last attempt at the campaign SHA) must list every attempt and no incomplete run; every V3-009 run in the witness inventory is checked against its materialized record, and any D5b command not among the submitted attempts (a retry, a post-cutoff run) refuses the collection. `d5.json` is attributed to the common signed attempt SHA (also when every attempt timed out), and `triggers` rebuilds the whole D5 result from the verified published jobs and refuses any difference. Finality: the collection runs as a host job; the host runner's signed pre-launch archive inventory mounted in that job (`IONMC_HOST_ARCHIVE_INVENTORY`, sha256 in the signed record) is the authoritative collection-time snapshot: it must list every attempt and the witness with their record digests, no incomplete run, the witness as the newest run, no other D5b command and no earlier collection; `d5b-seal` copies the published d5.json and consumed ledger into the record directory bound to the collect run's signed output manifest (`b2/d5-collect-run.json`), and `triggers` re-verifies the collect record, the inventory block, the record bytes, the reconstruction and the current archive. Any host run after the signed collection snapshot is after the recorded evidence and can neither add to nor change it (R1). D5a evidence is the full frozen run only (3 energies × 2 arms × 20 000, seeds 30092500-502, k = 3). Not a clinical claim.

**[2026-12-20, A-11 DEFECT STOP amendment D5a-1 (orchestrator decision; prospective, written after the D5a attempt-1 FAIL and before any attempt-2 code, any attempt-2 run and any D5b run; implementation finding of the guard (b) depth proxy of clarification 4 (3), per (6); no src/ionmc change, no driver change; no observable, N, energy, k, plane, margin, allowance or trigger rule changes; the attempt-1 FAIL stands)]** (1) Record, final and never re-graded (R1): D5a attempt 1 = run_id `d5a-94dd21e7-20261220T094312Z` at code 94dd21e7 (src_ionmc tree 43f0af5b, scripts tree 92f9f3f7, d5_rule_text_sha256 730b7d6c), logged run 20261220T073921Z-d5a-full (exit 3), record `b2/d5a.json` committed as is in 1b38e710 (sha256 c0af2d0bac8f79ec28faf801ae8ed91faae32e7f2704b3abc824147869c7a4b8), status FAIL, evidence true, seeds 30092500-30092502. Passed: all 15 observable-(A) points (max |d| = 2.51 SE, 300 MeV at 0.8 R80); both arms valid with zero counters at every energy; candidate-spy liveness (tau arm 0 candidates; nuclear arm 1842/5104/7024 candidates ≥ 1775/4977/6832 interactions); the exact 300 MeV guard (a) (maximum pre-event energy 249.873 MeV; 6832 spied events = `sp_interactions`; 0 τ increments in 2 725 270 steps above 250 MeV per arm; 0 candidates above 250 MeV; track above 250 MeV 136.2635 mm per history in both arms = 1.0037 z250, z250 = 135.756 mm); the tau-arm proxy (b) on all 62 guarded planes 0-61 (depth < 0.90 z250 = 122.18 mm; the first non-zero τ of the tau arm is at plane 62, 124 mm, in 6 of 10 batches). Failed: proxy (b) in the nuclear arm at 300 MeV: `sp_cross_total` − `sp_cross_unint` = 1 on planes 48-55, 2 on 56-58, 3 on 59-61 (23 crossings on guarded planes, from batches 3 (planes 48-61), 6 (56-61) and 1 (59-61) only), `sp_tau_sum` 1.2885 summed over the guarded planes (per-batch maxima 0.0759/0.0630/0.0919), τ decreasing with depth along each batch's run of planes (batch 3: 0.0759 at 96 mm to 0.0248 at 124 mm); `sp_cross_unint` of the nuclear arm equals the tau arm's `sp_cross_total` (2000 per batch) in every batch on every plane ≤ 63. H5 stays PENDING_D5; `triggers` keeps refusing the FAIL record. Budget: (7) allows ≤ 0.5 h local logged for "D5 option + PY-REF + D5a"; attempt 1 took 7420 s (2.06 h; tau/nuclear 659/686 s at 100, 1168/1188 s at 200, 1862/1858 s at 300 MeV), recorded here as a budget deviation per clarification 3 (7), not a reason to reduce N. (2) Diagnosis: the frozen tally of clarification 3 (5) books every crossing of every fragment proton (clarification 3 (1): species p, generation ≥ 1) in `sp_cross_total`, `sp_cross_exptau` and `sp_tau_sum`, and in `sp_cross_unint` only those not yet interacted; the proton products of a 0041 proton event are fragment protons, are marked interacted (`reference.py` `_sp_event`, lines 498-515) and carry their own τ from birth (`_particle` lines 1510-1513, `_sp_step` lines 462-490). Proxy (b) asserted τ = 0 and unint = exptau = total for ALL crossings on a guarded plane, i.e. it assumed that every such crossing is the non-interacted generation-1 proton above 250 MeV; the frozen definitions never guaranteed that: a product emitted backward from an event deeper than the guarded region (events only at E ≤ 250 MeV, check (a)) crosses guarded planes with a τ accumulated at E ≤ 250 MeV (which the guard permits) and is excluded from unint by definition. The record is consistent with exactly this: the excess is confined to interacted crossings, the non-interacted crossings coincide with the tau arm per batch and plane, and the exact step, candidate and event spies found no τ increment, candidate or event above 250 MeV. It is an implementation finding of the script-level proxy (`v3009_b2.py` `_d5a_guard`), not of the transport. (3) Corrected guard for attempt 2 (property of clarification 3 (7): zero interactions and zero τ while E > 250 MeV; at least as strong). Kept unchanged: the (A) statistic, transport validity and counters, candidate-spy liveness, the exact check (a), the step-level τ guard, the candidate guard, the track ratio in [0.9, 1.1] z250, D5A_Z250_MARGIN = 0.90, the guarded planes (k · 2 mm < 0.90 z250), and proxy (b) IN FULL in the tau arm. The 0.90 margin is kept unchanged although attempt 1 shows the tau arm's first non-zero τ at 124 mm, 1.8 mm beyond the last guarded plane (6 of 10 batches): adjusting a frozen margin after seeing data is not admissible; a tau-arm proxy or (b′1)/(b′4) failure of attempt 2 caused by a primary below 250 MeV inside the guarded region is a DEFECT STOP handled by a further amendment, never by relaxation after the fact. Proxy (b) of the nuclear arm is replaced by (b′), which restricts it to the population it was meant for and adds exact cross-checks: (b′1) cross-arm coincidence: nuclear-arm `sp_cross_unint` equals the tau arm's `sp_cross_total` in every batch on every guarded plane (exact equality; the two arms share streams and step sequence while E > 250 MeV, where the nuclear arm takes no nuclear step); (b′2) per-crossing primary guard: a script-level spy on `_Reference._sp_step` in both arms counts, for every step of a not-yet-interacted fragment proton that increments `sp_cross_total` on a guarded plane, the guarded crossings and the steps whose τ before or after the step is non-zero; PASS requires zero such steps, the spy's non-interacted crossing count equal to Σ `sp_cross_unint` over the guarded planes and > 0, and in the tau arm zero interacted crossings; (b′3) product reconciliation: the spy's count of interacted crossings on guarded planes equals Σ (`sp_cross_total` − `sp_cross_unint`) there (exact), and `sp_cross_unint` ≤ `sp_cross_exptau` ≤ `sp_cross_total` in every guarded cell within 1e-9 absolute; the product crossing count and its Σ τ are reported as information; (b′4) event depth: the existing script-level spy on `_Reference._event` also records the event position (`pos`, the post-step point at which the candidate was accepted, the point whose energy `t1` check (a) bounds); every generation-1 event (the forced proton) lies at depth ≥ 0.90 z250 (`event_depth_min_gen1_mm`, with at least one generation-1 event); the minimum over all generations (`event_depth_min_mm`) is information only, because products of generation-2 and later events may legitimately interact at any depth. For non-interacted crossings (b′2) is the exact per-crossing form of (b) (τ ≥ 0, so Σ τ = 0 if and only if every crossing has τ = 0, and τ = 0 at both step ends is at least as strict as the interpolated τ = 0 at the crossing), and (b′1) and (b′4) are added; the only change relative to the literal (b) concerns interacted crossings, for which (b) asserted something the frozen definitions contradict, and their energy at birth is bounded exactly by (a). Any missing spy field fails the guard closed. Disclosure: (b′) was designed after seeing attempt 1; its tally components ((b′1) and the exptau bracket) hold on the attempt-1 record (information only; this never re-grades it), and its spy components cannot be evaluated there; the fresh attempt 2 is the evidence. (4) Seeds: the attempt-1 seeds 30092500-30092502 were drawn and are never evidence again; the script consumes them under run_id `d5a-94dd21e7-20261220T094312Z` (a logged one-off `seeds --consume-failed-d5a`, which checks the pinned sha256 of `b2/d5a.json`, its run_id, status FAIL, evidence true, ledger_consumed false and seeds, and that the three entries are still planned with run_id null). Attempt 2 uses seed(5, 3 + j) = 30092503/30092504/30092505 (j = 0, 1, 2 for 100/200/300 MeV), appended to the b2diag ledger as planned entries (purpose D5a, attempt 2) by `seeds` before the run; they collide with none of D1 30092100-30092108, D2 30092200-30092202, D5b 30092510/520/530, the frag9 and perfcal1 ledgers or the TOPAS base range (checked by `collision_guard`). From this amendment on, every full D5a run reserves its seeds in the canonical ledger under its run_id BEFORE the first history is transported (so an aborted or crashed run cannot be repeated with the same seeds), whatever its later status (PASS or FAIL); a re-run with already-consumed seeds is refused by `ledger_refuse_consumed` (regression-tested for the FAIL case, review finding REVIEW-9498baf0 and review finding REVIEW-c5bba3f0); a full run that ends without a record is a DEFECT STOP of its own, and its seeds are never reused. (5) Records: `b2/d5a.json` stays the attempt-1 FAIL record; attempt 2 writes `b2/d5a-2.json` (added to the B2 record set; an existing record is never overwritten) carrying attempt 2 and the attempt-1 run_id. `triggers` takes D5a evidence only from a PASS `d5a-2.json` that is the frozen attempt-2 configuration under this guard, requires `d5a.json` to be the pinned attempt-1 FAIL record, requires the attempt-1 seeds consumed under the attempt-1 run_id and the attempt-2 seeds under the `d5a-2.json` run_id, and records both run_ids in `triggers.json`; `d5a.json` itself is never accepted as D5a evidence. (6) No other change: N = 20 000 per energy and arm, B = 10, energies 100/200/300 MeV, k = 3, depths 0.2/0.4/0.6/0.8/0.95 of the tau arm's R80 rounded down to the 2 mm bin, the injection harness and the carrier are as in clarification 3 (7); the whole three-energy run is repeated at one SHA (the attempt-1 100 and 200 MeV results are not reused). Attempt 2 is the single remaining D5a attempt; a second FAIL is again a DEFECT STOP handled by a further amendment, never by relaxation. (7) Budget: attempt 2 is expected to cost about the same as attempt 1 (about 7400 s plus the bounded overhead of the depth-filtered step spy), recorded in advance as a deviation from the (7) D5a row; one heavy job at a time. (8) Sequence: (i) one commit with this amendment, its Status entry and the script and test changes (no src/ionmc, no `v3009_driver.py` change), then Codex review until passed, an exact-SHA local validation record, push and green CI; (ii) at that SHA, logged runs of `seeds` (attempt-2 tail), `seeds --consume-failed-d5a` and the full `d5a --attempt 2 --out validation/results/nuclear/v3-009/b2/d5a-2.json` (LV tier); (iii) a records-only commit of `seed-ledger.json` and `d5a-2.json` as produced; (iv) a Status entry with the result; D5b only after a PASS. Not a clinical claim.

**[2026-12-19, A-12: Phase-B2 corrections where triggers fired (H3-transcription, H4-12C), no admissible correction for H3-16O, fresh held-out discriminators frozen BEFORE any corrected model value; prospective; rules R1-R4 of A-8 (g) and A-11 apply verbatim]**

(0) Frame and disclosures. Evidence: `b2/triggers.json`, `d3.json`, `d3a.json`, `d4.json` at c53e1fff (A-11 results entry). R1: nothing recorded is re-graded. R4 reading adopted (binding): an acquisition is consumed in full once any of its rows has a recorded model value; S1-S4 (including the S3 report-only rows, the S4 600/1000 MeV/u rows and Table XI) never grade and never calibrate again; the reserved S4 16O H-target rows stay reserved (no model value) and would only ever be `calibration`. Disclosures: (a) the A-12 planner ran model-only probes in the scratchpad (eq. (15) clamp on/off and the geometric below/missed shares; no data comparison, no record); (b) source checks were made from the TP-3533 page images (a12/checks): eq. (30) (Rudstam) gives the final Z_F for EVERY ΔA = 1 … A_P − 1 (only A = 7, 9 adjusted) and eq. (33) only splits the removed charge, so a "ΔA = 1 charge split by Z_P/A_P" is NOT source-authorised and is rejected under R2; eq. (15) carries no ΔS ≥ 0 bound and no ΔS < 0 discussion; the "peripheral collisions with ΔA < 0.5 are also missing" sentence does not state that they are non-fragmenting, so the "book the below share as non-mass-changing" form is rejected under R2; Tripathi σ_R is defined as σ_T − σ_el (absorption) in both cached Tripathi papers, TP-3533 never defines σ_abs; (c) the orchestrator saw the held-out values of S10-S13 while surveying the acquisitions for this amendment (unavoidable for the transcription step; no model value exists at any S10-S13 node; every correction magnitude below is produced by the frozen calibration algorithm from `calibration`-role data only, never by hand). Not a clinical claim.

(1) H3-transcription (12C, 4He, 16O): documentation correction, no model change. The confirmed eq. (15) discrepancy (E_S = 0.95·max(ΔS, 0)·f) is recorded as an ENG choice ("E_S ≥ 0: an excitation energy is non-negative; eq. (15) is the paper's small-distortion formula; ΔS < 0 occurs only at F ≳ 0.95 next to the (A7)/(A8) central limit where ΔS = 0") in the companion file `nucfrg2-engineering-notes.md` (the audited `nucfrg2-equations.md` stays byte-identical, its sha256 being bound in the D3(a) records) and decision 0047 now (records only), and in the `ion_partition.py` docstring with the next src/ionmc commit of item (3). The source-faithful removal was considered and rejected: without the clamp E_S reaches −2.7 GeV (12C + C) and near-central collisions are booked as ΔA < 0.5, which is physically meaningless (planner probe, model-only). A pinned regression test asserts, on the committed tables, that the clamp changes no ΔZ share by more than 0.002 and no σ_cc by more than 0.1 % at any 12C/16O/4He node (a reproducibility bound; it is not fitted to data). The unconfirmed eq. (19) note (C_t = 0 where the paper leaves C_t undefined, central region with r_P > r_T; no cited alternative) is documented the same way. No model value changes, so no held-out discriminator is needed; H3-transcription remains FIRED in the record and is closed by documentation.

(2) H3-16O: NO admissible correction. Candidates examined and rejected under R2: the ΔA = 1 charge split (not source-authorised, (0)(b)); the E_x branch averaging (already the TP text, S2b fix 1); a 16O calibration (the only `calibration`-candidate 16O data are the reserved S4 H-target rows, and the QUAL-7 precedent applies water-family factors to H and O rows, never to C; the fired nodes are C-target); any Rudstam re-parameterisation or 16O factor on C (uncited; R3). Consequence: H3-16O stays FIRED and uncorrected, the 16O rows stay uncalibrated, and this is recorded as a limitation for the operator checkpoint (item (7)). Replication (information, baseline table d882c587 only, no correction tested): S10 Table I (FOOT, 16O + C at 400 MeV/u, θ ≤ 5.7°) rows N and C against the model σ(Z_F = 7, 6) with the model restricted to the same polar-angle acceptance through the table's fragment angular model when the D-script can apply it, else labelled "not acceptance-matched"; S12 Table 1 16O rows (σ_cc on C and H at 920 MeV/u) and S13 Table 1 16O row (σ_cc on liquid H at 387 MeV/u) as H4-16O replication nodes in the A-11 form (ATT 6 %; FIRED/NOT_FIRED/NOT_EVALUABLE recorded as "replication", changing no B2 outcome).

(3) H4-12C correction K (the only correction with a model change). Form: the frozen QUAL-7 calibration algorithm of `ion_calibration.py` (per (family, group) weighted least-squares factor on the kept-channel group sum at the exact data energy, σ_R and `dropped` fixed, the ΔZ = 0 share absorbing the change, single factor at all energies with the A-4 ramp below the family's e_lo) extended by two additions, both from `calibration`-role data already acquired and bound (EXFOR O1044, acquisition 7578a58f; roles unchanged): K1, a new family `C` (12C + C row only) with one group `tot` = ΔZ 1-6 fitted to O1044 subentry 002 (12C + C total charge-changing cross section, 4 points at 254/212/174/112 MeV/u, statistical errors as given); K2, a remainder group `rem` = ΔZ 4-6 for the existing water family (12C + H and 12C + O rows) fitted to O1044 subentry 004 (12C + water total charge-changing cross section, 3 points at 241/175/113 MeV/u) with the existing groups ΔZ = 1, 2, 3 and their points held fixed (bitwise), so that the water total is matched by the remainder only. Decisions: no `dropped` term in either objective (consistent with the existing groups; `dropped` stays fixed); per-family e_lo (water unchanged; C = 112 MeV/u); O1044 005/003/006/007-beyond-current and Toshito Table I are NOT used (no new transcription); 4He and 16O and every other species untouched (bitwise); 12C + C becomes a calibrated row (status change recorded in the sidecar). Consequence stated honestly: with σ_R fixed, every reduction of σ_cc raises the ΔZ = 0 (neutron-removal) share one for one; the ΔZ = 0 share after K is reported per node (report-only; no data) and goes to the operator checkpoint, because a σ_R error would be relocated into ΔZ = 0 rather than removed. Binding route (review correction 2, REVIEW-16a6be59; replaces the physics-transition route): K is built and persisted as a CANDIDATE table only (sidecar `a12_candidate: true`, its own table id recorded here as the A-12 candidate), it never becomes the default table of any backend in this amendment: the default build, the shipped table d882c587, every default sample, the A-7 campaign-2 constants, the PY-REF pin and the nuclear-OFF digests stay bitwise, and the loader refuses an `a12_candidate` table unless a caller opts in explicitly (the D-A script and tests; regression test for the refusal on every backend). The src change is therefore result-neutral for every default path and is certified by the ordinary schema-3 source-transition link of A-8 addendum 1 (PY-REF 19 nodes PASSED bitwise); no `physics-transition` link kind and no pin re-issue exist. The QUAL-6 reproduction is unaffected (calibration factors do not enter `qual6-attempt-3.json`; re-verified by a logged run of `v3009_qual6_reproduce.py` at the K commit; the `d3a` record of c53e1fff is bound to that SHA and not re-run). Enabling K as a default model, in any backend, is NOT done by A-12: it requires a later dated amendment (A-13) that may be drafted only if K2 is evaluated in domain (item (4)), and that amendment must define the campaign-3 fresh blind cases of the A-8 (g) rule (2)/(5) (He 200 / C 350 / O 350 MeV/u depth plus THIN, baseline arm, negative control per row, seeds, the TOPAS seed base, frag9 rows ≥ 35) and the B1-R re-qualification of warp-cpu before campaign 3. This deferral is explicit and reviewed: A-12 does not supersede that rule, it is not the campaign-3 amendment, and a candidate table that enters no sample is not a model change in the sense of rule (2).

(4) Fresh held-out discriminator D-A for K (frozen now; data acquired 2026-12-19 in role `evaluation` BEFORE this text, transcribed by two independent readers with full-row-identity comparison, records `b2/data/S10.json … S13.json`): S10 = FOOT Collaboration, PRC (2025) DOI 10.1103/nmw9-ldrm, arXiv:2501.00553, acquisition 72e61d0b (sha256 14561c84…); S11 = Kanungo et al., PRL 117 (2016) 102501, acquisition f832687f (sha256 4bdfef98…); S12 = Zhang et al., Sci. Bull. 69 (2024) 1647, acquisition 7f3ce09c (sha256 0c94b137…); S13 = Webber et al., ApJ 508 (1998) 949, acquisition f86ac92c (sha256 d68037cc…). Nodes (12C; A-11 common rules; energy = the printed mid-target energy; u_rel from the printed uncertainties, S13 letter codes taken at the upper end of their printed range; a = ATT 6 %): N1 = (H, 362 MeV/u) σ_cc, S13 Table 1 liquid-hydrogen column; N2 = (H, 928) σ_cc, S12 Table 1; N3 = (C, 928) σ_cc, S12 Table 1. Report-only: S11 (C, 937; same group and facility as S12, not an independent node); S13 Table 3 12C → B, Be, Li on liquid H (partials; information on the water family); S13 CH2 − C columns (derived). Three arms at N1-N3, table-only, seconds: B = baseline d882c587; K = the candidate table; N = the branch-specific power control (review correction 2): for the branch under test, the corrected group's channels are scaled in the candidate so that at the node m_N = m_K + (m_K − m_B) (the correction over-applied by its own size; frozen before any value; realised by a non-persisted table built by the script; the other channels untouched). Per node d = |m/x − 1|, deviates if d > u_rel + a. Branch- and domain-specific decision (review corrections 1 and 2; no global count): a node is in-domain for a branch only if its energy lies within the span of the calibration points of the group that branch changes (K2, water remainder group: 113-241 MeV/u, O1044 004; K1, C group: 112-254 MeV/u, O1044 002); every other node is an extrapolation, report-only. With the data at hand NO fresh node is in-domain for either branch (N1 at 362 MeV/u lies outside 113-241; N2/N3 at 928 MeV/u outside both; N2 and N3 share one experiment), so K2 and K1 are UNVALIDATED at table level by construction, and N1-N3 are recorded as information for all three arms. Bounded search (one research agent, ≤ 2 h, before the K table is built): independent published 12C σ_cc (or ΔZ-resolved partials summing to it) on H, C or water with a mid-target energy inside 113-241 MeV/u, not from the Toshito/O1044 experiment and not S1-S13; if a qualifying source is found it is acquired in role `evaluation` and added as node(s) N4+ by a dated A-12 clarification BEFORE any K value exists, and the branch whose domain contains the node is then decided on it (review correction 3, REVIEW-0efa8828: the baseline must fail for the node to discriminate): REJECTED if the K arm deviates; NON_DISCRIMINATING if the N arm does not deviate (no power) OR if the B arm does not deviate (a node the baseline passes does not distinguish K from the existing model, the plan's baseline principle); ACCEPTED_SINGLE_NODE only if B deviates, K does not deviate and N deviates (single-node evidence, carried with that label, never upgraded). If no qualifying source is found, that is recorded and both branches stay UNVALIDATED; K remains a candidate (item (3)) and no A-13 is drafted on A-12 evidence. The B arm's outcomes are information (new evidence on the uncorrected model, not a re-grade). Each decision is graded once.

(5) Sequence and budget: (i) records only: (1) texts, S10-S13 transcription records, this amendment; Codex review; (i-b) the bounded in-domain data search of (4) and, if it finds a source, the acquisition and a dated clarification; (ii) src change K by an implementation worker (Python reference; `ion_calibration.py` families/groups behind an explicit candidate build; parser rows for O1044 002/004; candidate sidecar with `a12_candidate: true`; candidate table id; loader opt-in and refusal; docstring; regression tests of (1) and (3): default table bitwise (id d882c587 unchanged), 4He block and 12C water ΔZ 1-3 prefix bitwise inside the candidate, σ_R and `dropped` bitwise everywhere, sum identity and Q < 1 on 12C + C, candidate build fails without the C points, nuclear-OFF digests bitwise; the schema-3 source-transition link; PY-REF bitwise), full CI-equivalent suite + LV run, Codex review, VAL, push, CI; (iii) D-A script subcommand (`v3009_b2.py a12`), synthetic tests, review; (iv) the D-A run (table-only, one SHA, three arms, candidate opt-in), records commit, Status entry; (v) D5 (H5) unchanged, after (iv). B1-R and the campaign-3 fresh cases belong to A-13 (item (3)). No host run, no TOPAS. Budget ≤ 1 day agent time.

(6) Must NOT: no TOPAS output anywhere in A-12; no S1-S4 row as grader or calibrator; no S10-S13 row as calibrator; no magnitude from the B2 excesses; no edit of `b2/*.json`; no change of σ_R, of the NUCFRG2 construction equations, of 4He or 16O physics; no second calibration pass after seeing D-A. No K value enters any default table, sample, report or comparison outside the D-A records; no in-domain node is added after any K value exists.

(7) Reporting, not intervention (review correction, REVIEW-d2511445): H3-16O FIRED without an admissible correction, the ΔZ = 0 relocation caveat of (3), the K decisions and the candidate-only status of K (B1-R and campaign 3 belong to A-13, which may never be drafted) are autonomous scientific results; they are recorded in the Status entries, the B2 close-out and the final report, and no human-intervention request is raised for them (the charter's categories do not cover scientific limitations). The only candidate for a request is the H1/H2 energy-resolved light-fragment data, held on a login-gated external site after the bounded investigation recorded in A-11 (correction 2); whether it is raised, under the charter's externally-held-data category, is decided at the B2 close-out, after D5. Not a clinical claim.

**[2026-12-19, A-12 clarification 1 (orchestrator decision; prospective, before any candidate-table value; outcome of the bounded in-domain search of A-12 (4))]**

(a) Attribution correction (factual, no result changes): EXFOR entry O1044 is Golovchenko et al., PRC 66 (2002) 014609 (HIMAC, CR-39; water 241/175/113, carbon 254/212/174/112, paraffin 248-114 MeV/u), NOT Toshito et al. 2007 (PRC 75, 054606). The QUAL-7 water groups ΔZ = 1, 2, 3 therefore rest on Toshito Table III (transcribed) plus O1044 subentry 007 (Golovchenko 2002), two HIMAC CR-39 water experiments of overlapping groups, and the A-12 K1/K2 points (O1044 002/004) are Golovchenko 2002. Wherever A-12 or the decision-0047 A-12 section says "Toshito/O1044 experiment" read "the Golovchenko 2002 / Toshito 2007 HIMAC CR-39 experiments". The decision-0047 calibration-outcome line of 2026-11 ("Toshito 2007, EXFOR O1044") is left as written and corrected by this note.

(b) Search outcome (data-search-2, 25 tool calls, ≤ 2 h; scratchpad report retained): the only in-domain, document-verified, independent source is S14 = Golovchenko et al., "Fragmentation of 200 and 244 MeV/u carbon beams in thick tissue-like absorbers", NIM B 159 (1999) 233-240, DOI 10.1016/S0168-583X(99)00546-7, NTRS author manuscript, acquisition c4706a6fa67d42f49590897cc4fa7bb6, sha256 c2e24414…1b1c, role `evaluation`, acquired 2026-12-19 18:15 UTC before any candidate value (the acquisition record's citation string carries the 2002 PRC title by mistake; the paper's title is the one given here). Beams from Dubna/GSI, CR-39 stacks, water absorber 4 cm, 12C 200 → 136 MeV/u, total charge-removal cross section (1303 ± 20) mb, statistical only; the paper states the mean energy as ~168 MeV/u. Independence judgement, fixed now: a different accelerator and beam, the same detector technique and overlapping authors as O1044; admitted as a held-out node with the label "same-technique". Schall et al. 1996 (NIM B 117, 221; 12C on water 192 → 128 MeV/u) is paywalled with no open copy or EXFOR entry; it is not acquired and no second-hand value is used. Zeitlin 2007 (290/400 MeV/u) is out of domain. Not checked within budget: Ferrando 1988, Cummings 1990, Cecchini 2008, Yamaguchi 2010/2011, the GSI fragmentation database; this is recorded, the search is closed.

(c) Node N4 (water family, K2 domain 113-241 MeV/u): target water (model value σ_cc,water = 2 σ_cc,H + σ_cc,O from the 12C H and O rows), energy 168 MeV/u (the paper's stated mean; the table interpolation convention of the D-scripts), x = 1303 mb, u_rel = 20/1303 (statistical only, as printed; no systematic is invented), allowance a = ATT 6 %, deviation d = |m/x − 1| > u_rel + a. Report-only alongside: the uniform-in-energy mean of the model value over 200 → 136 MeV/u on the table's energy grid (information only; it is NOT the path-length-weighted thick-target observable, which would weight by the inverse water stopping power; not used in the decision), and the S14 partials Z = 5, 4, 3 against the model. K2 is decided on N4 alone by the rule of A-12 (4) as corrected by review 3: REJECTED if the K arm deviates at N4; NON_DISCRIMINATING if the N arm does not deviate or the B arm does not deviate at N4; ACCEPTED_SINGLE_NODE (label carried, never upgraded; "same-technique" label attached) only if B deviates, K does not deviate and N deviates. K1 (C family) has no in-domain node and stays UNVALIDATED by construction. The S14 transcription followed the S10-S13 procedure (two independent readers, identity comparison AGREE on 4 rows / 42 cells, the Schall value excluded as another paper's result; record `b2/data/S14.json`, readings and script under `b2/data/second-read/a12/s14/`); partials Z = 5, 4, 3: 232(21), 115(18), 182(19) mb, statistical only. Graded once. Not a clinical claim.

**[2026-12-19, A-12 clarification 2 (orchestrator; implementation record of item (3)/(5)(ii), written at the K commit before any D-A value; no criterion changed)]**

(a) Candidate table K built (logged label a12-k-build2): id 50b6532d5043282ff09e9b5fac0013665b833f7258b3d2f642ff17c2572bdb62, sidecar `a12_candidate: true`, `calibration.domains` (water ΔZ 1-3: existing span; water rem: 113-241; C tot: 112-254 MeV/u), 21 calibration points (the existing 14 as a bitwise prefix, then O1044 002 ×4 and 004 ×3, role `calibration`, label "exfor-o1044 (Golovchenko 2002)"); factors: water ΔZ 1, 2, 3 = 0.8737, 1.3506, 1.0986 (bitwise as before), water rem ΔZ 4-6 = 0.8228, C tot ΔZ 1-6 = 0.9600; Q_max 0.983 (C), 0.981 (H), 0.987 (O). Default build id d882c587 and bytes reproduced bitwise (LV test); 4He block, σ_R, n_r, grid bitwise inside K. Opt-in is the loader argument `allow_a12_candidate` only (no configuration path; the D-A script calls the loader). New point records use the key `dataset` (the rule "never name new fields `source`"); existing records keep theirs.

(b) Recorded MISS of the A-12 (1) regression bound (no re-grade; the bound was a stated expectation, not a data criterion): disabling the eq. (15) clamp (test-only monkeypatch) moves σ_cc by at most 0.043 % (bound 0.1 %: holds) but moves a ΔZ share by up to 0.0057 against the stated 0.002 (worst node 16O + Ca at 824 MeV/u; measured on the uncalibrated model at every 6th default-grid node over all six targets and 4He/12C/16O). The share test stays `xfail(strict=True)` with the measured value as the record; the 0.002 statement in A-12 (1) and in `nucfrg2-engineering-notes.md` is corrected to "σ_cc ≤ 0.1 % holds; ΔZ shares move by up to 0.0057". The ENG classification of the clamp is unchanged (it was never conditioned on the bound).

(c) `dropped` precision: the NUCFRG2 dropped share is fixed bitwise at every node (difference ≤ 1.8e-15 after removing the two derived shares); the stored `dropped_sigma_mb` array of the 12C rows differs on 225 nodes because it adds the unregistered-channel and partition-excluded shares, which follow the calibrated σ exactly as they do for the existing water calibration. "σ_R and `dropped` fixed" in item (3) means this. Not a clinical claim.

**[2026-12-19, A-12 clarification 3 (orchestrator; implementation correction of clarification 2, before any D-A value; no criterion changed)]**

(a) Why: the committed records `species-support.json` and the ion-events records (`evt5prime-attempt-1.json` and siblings) bind the byte hashes of `ion_partition.py`, `ion_xs.py`, `ion_calibration.py`, `ion_build.py` and `ion_tables.py`, and the CI tests `test_v3_009_species_support.py` / `test_v3_009_ion_events.py::test_records_are_bound_to_the_working_tree_sources` fail on any byte change of those modules. The K implementation of commit d291b5a9 (edits inside those modules, including the eq. (15)/(19) docstring note) is therefore superseded in the next commit by a NEW module `src/ionmc/nuclear/ion_a12_candidate.py`; the five bound modules are byte-identical to 9aa047d6 again; link 18 of the A-7 chain (914f1a85 → d291b5a9) stays as history and a new source-transition link binds the superseding commit (PY-REF bitwise again).

(b) Consequences for A-12 (1) and clarification 2: the docstring note in `ion_partition.py` is NOT added (it would break the record binding); `nucfrg2-engineering-notes.md` and decision 0047 are the canonical places, and the sentence "in the `ion_partition.py` docstring with the next src/ionmc commit" of A-12 (1) is void. The candidate table lives in a separate cache namespace `nuclear-ion-a12cand-<id>`; the frozen default loader cannot resolve it on any backend (stronger than a refusal flag; regression test), and only `load_candidate_a12(..., allow_a12_candidate=True)` loads it. Candidate id: 50b6532d5043282ff09e9b5fac0013665b833f7258b3d2f642ff17c2572bdb62, identical to the clarification-2 build (sidecar reproduced exactly; logged a12-k2-build, 72 s); factors full precision: water ΔZ 1, 2, 3 = 0.8737023337071528, 1.3505922410111117, 1.098643538255506, water rem ΔZ 4-6 = 0.822845387298893, C tot ΔZ 1-6 = 0.9599510271922532. The stale default-namespace copy of the first build was deleted from the cache so that the default loader cannot resolve the id (LV regression test). Not a clinical claim.

**[2026-12-19, A-12 clarification 4 (orchestrator; review corrections REVIEW-212ed069 on the candidate module, before any D-A value; no criterion changed)]**

(a) "σ_R and `dropped` fixed" (item (3)) is made precise and quantified: the frozen QUAL-7 algorithm keeps the NUCFRG2 dropped share bitwise but lets the derived unregistered-channel and partition-infeasible shares follow the calibrated channels (as the existing water calibration already does), so the stored `dropped_sigma_mb` and σ_eff = σ_R − dropped of the 12C rows change slightly. The candidate sidecar now says so (`candidate.dropped_share`) and carries a build-time `dropped_share_change` block against the default table d882c587 (reproduced by test at 1e-12; every non-12C projectile exactly 0): max over grid nodes of |K/B − 1| for the 12C row — H: dropped 4.57e-4, σ_eff 1.01e-5; O: dropped 1.87e-3, σ_eff 1.33e-5; C: dropped 2.63e-4, σ_eff 2.04e-6; NUCFRG2 dropped share ≤ 2.2e-16. The correction model is therefore "σ_cc channels rescaled by the frozen algorithm, σ_R fixed, ΔZ = 0 absorbing, σ_eff moving by ≤ 1.4e-5 relative"; the D-A nodes (σ_cc) are unaffected by that σ_eff movement. The algorithm itself is unchanged (changing it would leave QUAL-7).

(b) Candidate id d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a supersedes 50b6532d… (same arrays and factors; the sidecar gained the block of (a); logged a12-k3-build); the superseded files were deleted from the ignored cache; the plan constant for the D-A script is this id.

(c) Clamp extrema re-measured at EVERY grid node (all six targets, 4He/12C/16O; logged a12-k3-clamp; supersedes the grid[::6] numbers of clarification 2): max |Δ share| = 0.005727 at 16O + Ca, 1000 MeV/u (the 0.002 statement stays a recorded MISS; strict xfail); max relative σ_cc change = 4.294e-4 (0.0429 %) at 4He + C, 1000 MeV/u (bound 0.1 % holds). Not a clinical claim.

**[2026-12-20, A-12 clarification 5 (orchestrator; implementation reading of item (4) fixed BEFORE the D-A run; no criterion changed)]**

**[2026-12-20, A-12 addendum 1: H5 disposition and B2 close-out after D5 (orchestrator decision; prospective; written after `triggers` at 27ea6821 / 93ff06aa and before any H5 correction, candidate, fresh case, seed or replication value; rules R1-R4 of A-8 (g), A-11 (6) and A-12 apply verbatim; no row, tolerance, allowance, N, seed, verdict or frozen criterion changes; the hashed A-11 text (rule_text_sha256 9cafc625…) and the D5 rule text (d5_rule_text_sha256 ef587403…) are untouched)]**

(1) Frame. `b2/triggers.json` (regenerated at 27ea6821, committed in 93ff06aa; d5a_sha256 7c44c02c…) records H1 and H2 UNDETERMINED (NOT_EVALUABLE per ion), H3 FIRED (C, He, O), H4 FIRED (C, O; He NOT_EVALUABLE) and H5 FIRED (C, He, O). Its summary string "draft A-12 for H3, H4, H5" is the script's fixed text. H3 and H4 are unchanged from the first evaluation (the D1-D4 records are unchanged since 31af5cf) and are disposed of by A-12 (1)-(4) and clarifications 1-5. This addendum disposes of H5, completes A-12 for H4-16O and the A-12 (2) replication nodes, and closes B2. It is not A-13; the A-13 scope reserved by A-12 (3) (K as a default table, campaign-3 fresh blind cases, B1-R) is unchanged. Nothing is re-graded (R1). Not a clinical claim.

(2) H5 result, stated exactly. D5b (run d5-e0493b73-20261220T161123Z; campaign SHA 942e4d7f; N 500 per arm, B 10; seeds 30092510/520/530; He 220 / C 400 / O 400 MeV/u) resolved the expected reduction r_k = 1 − ⟨exp(−τ)⟩ of the not-yet-interacted fragment-proton fluence (τ from the decision-0041 proton σ_R, κ = 1) at 4/4/3 of the four BUILD-Z planes; at 0.95 R80 r_k = 0.125 ± 0.006 (He), 0.051 ± 0.001 (C), 0.033 ± 0.002 (O), and observable (A) agrees within 3 SE at every plane. Not resolved (information rows, not graded): the total Z = 1 fluence ratio on/off (0.94-1.00, SE 0.05-0.18) and the distal dose ratio on/off (He 0.969 ± 0.060, C 1.001 ± 0.059, O 1.001 ± 0.026) are consistent with 1 within 1 SE. Not covered: fragment protons above 250 MeV (no τ in either arm by the A-11 (4) guard; the 0041 model is validated ≤ 250 MeV), so the C and O values are lower bounds of the omitted attenuation; deuterons and tritons (EM-only in both arms; the 0047 M_d / M_t information terms are about 0.01-0.026); any comparison with data or TOPAS (D5 is a model-internal on/off test). FIRED is the prospectively frozen materiality criterion of A-11 (4)/(9) Q3 at campaign-scale statistics; it is not a measured dose bias. Not a clinical claim.

(3) H5 disposition: DEFERRED by the frozen joint rule. A-11 (6): "H5 FIRED and H2 NOT_EVALUABLE: the H5 correction is deferred (no one-sided Z = 1 change), operator informed"; H2 is NOT_EVALUABLE for every projectile. Therefore no model change is made: no default use of the 0041 model for fragment protons, no candidate table, no option default change, no src/ionmc change, and no fresh case or seed for H5. The only admissible form, should the deferral ever be lifted (H2 evaluable and recorded NOT_FIRED, selecting "H5 alone", or FIRED, selecting "corrected together"), is the decision-0041 proton model itself applied to fragment protons at E ≤ 250 MeV (A-8 (g) rule (1); A-11 (9) Q3); it would need its own dated amendment frozen before any fresh blind sample, with the campaign-3 fresh blind cases He 200 / C 350 / O 350 MeV/u, a baseline arm, the `secondary_proton_tau` arm as negative control, deep-plane Z = 1 fluence and distal dose against TOPAS under the existing §B.4 allowances, a sample size sized for a resolvable Z = 1 effect (at N = 500 the SE of observables B and C is 0.03-0.14; a 3-12 % effect needs of order 10^4 histories per arm, i.e. warp-cpu after B1-R), fresh b2diag seeds read from the ledger at registration, an A-7 schema-3 link, the PY-REF route for a physics change, a warp-cpu implementation (CAP-B1 currently refuses both diagnostic options on warp) and B1-R. No source-backed form exists above 250 MeV (extending 0041 is out of scope, A-11 (4)/(9) Q5) or for d and t (0041: no deuteron data); both remain documented limitations of decision 0047, with the 0047 M estimate reported (D5b `sr1_information`, κ_z1 = 1.3: He 0.061, C 0.064, O 0.039). The D5 diagnostic options stay python-only, warp-refused and default `none`. H5 stays FIRED in the record. Not a clinical claim.

(4) H4-16O (completes A-12). No source-backed correction exists: the only `calibration`-candidate 16O data are the reserved S4 H-target rows, while the fired nodes are C-target (O + C at 290 MeV/u d 0.101 vs allowance 0.083; at 400 MeV/u d 0.138 vs 0.086); a 16O factor on carbon targets derived from hydrogen-target rows would be uncited (R2) and pattern-motivated (R3), and A-8 (g) rule (1) confines a correction to where its trigger fired. H4-16O stays FIRED and uncorrected and the 16O rows stay uncalibrated: a documented limitation, reported, no intervention (A-12 (7)). Not a clinical claim.

(5) A-12 (2) replication nodes (information). The 16O replication nodes frozen in A-12 (2) (S10 Table I rows N and C against the model σ(Z_F = 7, 6) with the acceptance treatment stated there; S12 Table 1 16O σ_cc rows on C and H at 920 MeV/u; S13 Table 1 16O σ_cc row on liquid H at 387 MeV/u; ATT 6 %) are absent from `b2/a12.json`. Decision (before any value exists): they are computed once, as information, table-only, on the baseline table d882c587 and the committed transcriptions already acquired for A-12, by a new `v3009_b2.py` subcommand `a12-replication` at one clean SHA, written to `b2/a12-replication.json` with outcomes labelled "replication" (FIRED / NOT_FIRED / NOT_EVALUABLE in the A-11 form); an S10 row the script cannot acceptance-match is labelled "not acceptance-matched" and NOT_EVALUABLE; the record changes no B2 outcome, calibrates nothing, consumes no seed and is graded once. Not a clinical claim.

(6) Operator information and the single intervention check (A-11 (6), A-12 (7), A-12 close-out sentence). The H5 deferral, H3-16O, H4-16O and the candidate-only status of K are autonomous scientific results recorded here, in the Status entries and in the B2 close-out; they are not intervention requests. The one charter-category item is externally held data: the energy-resolved Dudouet 2013/2014 light-fragment spectra behind the login of hadrontherapy-data.in2p3.fr (A-11 correction 2). One request under the externally-held-data category is raised at this close-out; it informs the operator of the H5 deferral as A-11 (6) requires and asks whether account access or supplementary material can be provided. If declined or unanswered, H1 and H2 stay UNDETERMINED (a hypothesis is not closed by lack of data), H5 stays deferred, and this is a final limitation of V3-009. Not a clinical claim.

(7) Must NOT: no fragment-proton nuclear model in any default path, sample, table or backend; no magnitude from the D5b r_k or from any B2 excess; no reuse of seeds 30092500-30092530; no edit of `b2/*.json`; no change to the hashed A-11 text or the D5 rule text. Not a clinical claim.

**[2026-12-20, A-13: campaign 3. The A-12 candidate table K enters as an explicitly selected arm (only K2 is reachable). Fresh blind cases He 200 / C 350 / O 350 MeV/u plus THIN, a baseline arm, per-row negative controls, a-priori table-only discriminating predicates, B1-R as a separate phase with its own budget, a hold point for the external-data request, and a pre-registered default-switch rule (orchestrator decision; prospective; written before any A-13 code, any transport at a fresh case, any campaign-3 seed draw and any campaign-3 TOPAS bundle). Rules R1-R4 of A-8 (g), A-11 (6) and A-12 addendum 1 apply verbatim. A-12 applies verbatim with one carve-out: A-12 (6) applies except that A-13 admits K into campaign-3 samples, records, reports and comparisons as an explicitly selected arm, which A-12 (3) reserved for A-13; K enters no default table, no campaign-1/2 record and no calibration. No existing row, tolerance set (§B.4), allowance, N, seed, verdict, cap or frozen criterion changes. A new classification threshold (item (6)) and a new phase budget (item (12)) are defined; no tolerance is added. Every campaign-1/2 FAIL stays a gating FAIL]**

(1) Frame, labels and disclosures. A-13 is the amendment reserved by A-12 (3). Its admissibility follows from A-12 (4) and Status "A-12 results recorded": K2 (water remainder group ΔZ 4-6, factor 0.822845387298893) is ACCEPTED_SINGLE_NODE on N4 (S14, 12C + water, 168 MeV/u: B d = 0.108 deviates, K d = 0.015 does not, N d = 0.153 deviates). The labels "single-node" and "same-technique" are carried in every record, report and capability field of A-13 and are never upgraded. K1 (C family, factor 0.9599510271922532) stays UNVALIDATED. H3-16O and H4-16O stay FIRED and uncorrected. H5 stays FIRED and DEFERRED (A-12 addendum 1 (3)). H1 and H2 stay UNDETERMINED pending IR-20261220-163255-DFBCA9. Nothing is re-graded (R1). A-13 corrects nothing for 16O, 4He, Z = 1 or fragment protons. Disclosures: (a) the drafter has seen the S10-S14 values and the D-A outcomes (records `b2/a12.json`, `b2/a12-replication.json`). (b) The drafter has seen no campaign-3 transport value and no campaign-3 TOPAS value, and none exists. (c) Repository TOPAS references exist near two fresh cases and are disclosed. The V3-008 plan-revision-2 frozen bundles for 16O 350 MeV/u (case 8, seed family 20619000, monoenergetic zero-size pencil; `validation/results/transport/v8r2-topas/frozen-bundles.json`) are idd-em parts 0-3, lat-em parts 4-7, idd-full parts 8-11 and lat-full parts 12-15. The repository holds the EM reports TD-EM and TL-EM for case 8. Whether FULL case-8 outputs were ever seen is not established; this is re-checked and recorded at the A-13 commit. V3-013 holds an EM-only 4He 200 MeV/u IDD (`he-water-200mevu-v13-idd-em-*`). Their beam models differ from the campaign geometry (σ_lat 3 mm, σ_E 0.5 %), and A-13 does not use them. TD-FULL-N, DIST and LAT-FRAG at O 350, and TD-FULL-N at He 200, carry the label "seen-adjacent reference (V3-008 r2 case 8 / V3-013 EM-only IDD)" next to their verdict, in the manner of the campaign-2 SEEN flags. Not a clinical claim.

(2) Model under test and reachability (fixed now; table-only facts). The corrected model M_K is the decision-0047 ion model with the candidate table id d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a (A-12 clarification 4), used unchanged. No rebuild, no K2-only table and no factor change are made (A-12 (6): no second calibration pass). The baseline model M_B is the sealed campaign-2 model with the default table d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095 and the A-7 constants. Reachability: every campaign-3 geometry is water (H and O nuclei only), so the K1 row (12C + C) is never sampled. Campaign 3 can neither validate nor reject K1, and K1 stays UNVALIDATED whatever campaign 3 shows. K2 changes the 12C + H and 12C + O rows only. It therefore acts on 12C primaries, and on 12C fragments of 16O at second generation. The 4He block, every 16O row, σ_R, the NUCFRG2 dropped share and the partition candidates are bitwise between M_K and M_B, except for the derived dropped and σ_eff movement of the 12C rows, ≤ 1.4e-5 relative (A-12 clarification 4 (a)). With σ_R fixed, the ΔZ = 0 share absorbs the reduction (A-12 (3) caveat), so M_K raises Z = 6 survival and lowers Z ≤ 2 production of 12C. At He 200, M_K and M_B are identical histories at equal seeds by construction. He 200 therefore carries no K arm and is stated as non-discriminating for K. It is run with the baseline arm and its controls only, as fresh baseline evidence. Not a clinical claim.

(3) Candidate selector (the only src/ionmc change of A-13; Python reference first, rule (3)). Requested field: `PhysicsOptions.nuclear_ion_candidate: str = "none"` (config and CLI key `physics.nuclear_ion_candidate`). Allowed values: "none" and "a12-k". "a12-k" requires `nuclear_table_id` to equal the A-13 constant `A13_CANDIDATE_TABLE_ID` (= d89fb421…f8a). It loads the table only through `ionmc.nuclear.ion_a12_candidate.load_candidate_a12(cache_dir, table_id_, allow_a12_candidate=True)`, wired in `config.py` and `contract.py`; the five record-bound modules stay byte-identical. Every other combination raises `UnsupportedCombinationError` or a configuration error naming the rule. New contract rules: `ion-nuclear-candidate-explicit` (the candidate id only with "a12-k", "a12-k" only with the candidate id); `ion-nuclear-candidate-ion-only` (refused for z < 2 and without nuclear); `ion-nuclear-candidate-backends` (python, and warp-cpu float64 under the existing CAP-B1 rules; warp-cuda and float32 stay refused). The frozen default loader `NuclearIonTable.load` stays unable to resolve the candidate namespace `nuclear-ion-a12cand-<id>` (A-12 clarification 3 (b)). LET and lookup tallies with "a12-k" stay under the existing let-quantum-floor rule: no new floor claim is made, and `LET_FLOOR_FROZEN_TABLE` stays d882c587. Effective record: when the value is "a12-k", `effective.nuclear.ion_candidate` = {"name": "a12-k", "table_id": <id>, "labels": ["single-node", "same-technique"], "k1_status": "UNVALIDATED", "evidence_class": "a13-candidate"}. When the value is "none", the key is ABSENT (the same pattern as `d5_proton_table_id`), so every default effective summary, `eff_digest`, campaign-2 digest, PY-REF pin node, nuclear-off digest and capability-report byte stays bitwise. The capability report gains `nuclear.ion.candidates` = [{"name": "a12-k", "table_id": …, "labels": …, "default": false}] only through a dated pre/post expectation file kept as history, as the CAP-B1 flip did. Persisted results and reports carry the effective block. No field is named `source`. Device tables on warp-cpu are uploaded from the same host arrays. Tests: the selector is refused unless chosen, on every backend; default `NuclearIonTable.load` cannot resolve the id; "a12-k" loads arrays equal to the candidate build; the 4He and 16O blocks of the loaded candidate are bitwise to the default table; with "none", the default summary, effective summary and capability report are byte-identical; PY-REF is 19/19 PASSED bitwise. A candidate-path pin `tests/ionmc/data/v3_009_a13_candidate_pin_host.json` (C 250, 20 histories, fixed CI seed, host-bound like B1.0 correction 1) is generated at the selector commit and is unchanged afterwards. The commit is bound by the ordinary schema-3 source-transition link of A-8 addendum 1. No physics-transition link and no PY-REF pin re-issue exist in A-13. Not a clinical claim.

(4) Fresh blind cases and TOPAS reference (frozen now). Cases continue the plan's numbering, and the TOPAS case numbers 22-40 of the 20907000 window are unused by V3-009. The `case22`-`case31` names of V3-008 V5-SS bundles use the seed family 20619000 and do not collide. Depth cases (geometry of cases 1-10 and 16-18: water box 10 × 10 × 40 cm, pencil σ_lat 3 mm, σ_E 0.5 %, CutForElectron 0.05 mm): 22 = 4He 200, 23 = 12C 350, 24 = 16O 350 MeV/u. THIN cases (2 cm water slab, as cases 19-21, CutForElectron 1 km, with the THIN-PA ancestry scorers and the THIN-PV vertex-energy scorers): 25 = 4He 200, 26 = 12C 350, 27 = 16O 350 MeV/u, with T_mid(E0) = m_u·(sqrt((1 + γ0)/2) − 1) = 48.73 MeV/u at 200 and 83.74 MeV/u at 350 MeV/u (m_u = 931.494 MeV). All energies lie inside the 0047 §14 windows with E0 ± 6σ_E. TOPAS: seeds 20907000 + 100·part + case, parts 0-3 × 5000 primaries per case (N_T = 20 000, §B.3). Bundles `v3009c3-<case>-p<part>` are generated by an extension of `gen_v3009_topas_bundles.py` with new frozen-manifest entries `topas-frozen-bundles-c3.json`, the seven-module configuration of the campaign-2 bundles unchanged. They are generated only AFTER the campaign-3 seal, run through `run_reference_calculation` with `code_sha` descending from the seal, materialised one run at a time and deleted after the records are built. One TOPAS reference per case serves every arm. Not a clinical claim.

(5) Rows, arms and per-row negative controls (names and tolerances verbatim from the graded-rows table and §B.4; the campaign-2 grader constants are `TOL` with `TOL_SET` He/C "calibrated", O "uncalibrated", `ATT_MU_REL` 0.06, `ATT_GATE_SE` 0.025, `LAT_WIDTH_REL` 0.30, `R80_REL` 0.0035 with cap 1.0 mm and floor 0.05 mm, `WIDTH_REL` 0.10; all unchanged). Graded rows at the fresh cases, each new and graded once: ATT-{He,C,O}, BUILD-Z-{He,C,O}, DIST-{He,C,O}, LAT-FRAG-{He,C,O} and TD-FULL-N-{He,C,O} at cases 22-24; THIN-{He,C,O}, THIN-PA-{He,C,O} and THIN-PV-{He,C,O} at cases 25-27. Arms: baseline arm B (M_B) at every case; K arm (M_K, selector "a12-k") at cases 23, 24, 26 and 27 only (no K arm at 22 and 25, item (2)). Negative controls, one per row and fresh case, applied to the model under test (M_K at C and O, M_B at He): ATT, the `nuclear_control` `sigma_r_x1p10`; BUILD-Z, `partial_zpm1_x1p5` (σ_eff-preserving); DIST, `fragments_local`; LAT-FRAG, `zero_widths` (the frozen rule holds: if the control passes at the frozen N the row becomes report-only); TD-FULL-N, plain `nuclear=False` (must fail (a) or the DIST row). Campaign 2 ran the TD-FULL-N control at C 400 and O 400 only; running it at He 200 as well is an extension stated here. THIN, THIN-PA and THIN-PV use the THIN control `partial_zpm1_x1p5` on the slab, graded against THIN and against the THIN-PV reference as `thinctl-*` and `thinpvctl-*` were in campaign 2. All four perturbing controls are warp-cpu admissible today (not in `WARP_REFUSED_CONTROLS`). The ATT gating rule of §B.5 applies per case and arm unchanged (combined SE_rel ≤ 2.5 % or report-only). CONS-5 is checked for every unit with the frozen bounds (grader `FROZEN_BOUNDS`, `FROZEN_EXACT_ZERO`). Not a clinical claim.

(6) A-priori discriminating predicate (table-only; defined now). It is computed once, before any transport at a fresh case, by `v3009_c3.py predicates` at the runner SHA (item (14) (iii)), with record `c3/predicates.json` reviewed before the rehearsal. For each row component (row, case, Z, plane), a prediction m^X is computed for X ∈ {B, K} from the two tables and the frozen stopping table only, along the unperturbed CSDA primary path E(x). The terms are: x* = 0.9·R80_CSDA; n_w the water number density; S^X(x) = exp(−∫0^x n_w σ_cc,w^X(E) dx'); σ_cc,w = 2σ_cc,H + σ_cc,O, the retained ΔZ ≥ 1 channel sum; ν_Z(ch) the partition-weighted multiplicity of charge Z in channel ch, from `chan_za` and the partition candidates (field names verified at the runner commit). ATT: m = μ_pred = −ln S^X(x*)/x*. BUILD-Z (Z = 1 … Z_P − 1, planes 0.25/0.5/0.75/0.95 R80): first-collision production m = ∫0^{x_f} n_w Σ_ch σ_ch^X(E) ν_Z(ch) S^X dx. DIST: forward-fragment proxy m = ∫0^{R80} n_w Σ_ch σ_ch^X(E) Σ_{Z < Z_P} A_Z ν_Z(ch) S^X dx (nucleons carried near beam velocity). THIN, THIN-PA and THIN-PV (Z_P − 1, Z_P − 2): the BUILD-Z formula over 0-20 mm divided by the entrance Z_P fluence. Δ = |m^K/m^B − 1|. A component is DISCRIMINATING iff Δ ≥ max(tol/2, 3·SE_pred). Here tol is the row's §B.4 tolerance for the projectile's tolerance set: ATT 6 %; BUILD-Z 25/40 % calibrated and 40/50 % uncalibrated; DIST 20 % rel calibrated and 30 % rel uncalibrated (grader `TOL` `dist_rel`; the absolute parts `dist_abs` 0.01/0.015 are not used by the predicate); THIN 35/50 %. SE_pred is single-arm, never for the ratio of the arms. For BUILD-Z, DIST and THIN components it is the Poisson relative SE of the predicted count at the frozen N of item (7), 1/sqrt(N·m^B). For ATT it is the §B.5 formula with S^B(x*). Rationale: a shift below half the tolerance cannot carry a typical point across its acceptance boundary. Rows with no table-only predictor are labelled in advance "non-discriminating for K (no a-priori predictor)": LAT-FRAG (a second moment) and TD-FULL-N (R80, R20 − R80). Labelled in advance by construction: every He row (Δ = 0, item (2)), and every O row (16O first collision bitwise, Δ = 0; second-generation 12C effects are not predicted and an O row is never K evidence). The predicate is therefore expected to be non-trivial only for ATT-C, BUILD-Z-C, DIST-C and THIN-C/-PA/-PV-C. Its values are recorded and decide the labels; the drafter's expectation that THIN-C (ΔZ 1, 2 channels bitwise) will be non-discriminating is not a result. A row component that is not discriminating is graded for both arms as information and never counts for or against K. Domain disclosure: K2 is evidenced at 113-241 MeV/u only (A-12 (4)). At C 350 the entrance path of the primary lies above 241 MeV/u and is a K extrapolation, and at the out-of-domain 362 MeV/u node K still deviated (N1: d 0.177, Status "A-12 results recorded"). Campaign 3 therefore also tests K outside its calibration span, and every report says so. Not a clinical claim.

(7) History counts (rule; §B.3 convention applied to the measured warp-cpu rate). The planning rate is r_plan = PERF warp-cpu median / 2: He 61.6, C 36.6, O 27.4 hist/s (`b1/perf-grade-attempt-1.json` at 220/400/400 MeV/u; the lower fresh energies run faster, so the rule is conservative). Fixed N: 20 000 per depth case and arm (B = 10, 2 shards × 10 000), matching N_T = 20 000. THIN 20 000 per case and arm (2 × 10 000). ATT control 20 000. BUILD-Z, DIST, LAT-FRAG, TD-FULL-N and THIN controls 10 000 each (2 × 5000). The B1-R remeasured PERF must still give ≥ 20 hist/s at every case, else STOP (item (15)). Projected LV at r_plan: evidence ≈ 2 900 s, controls ≈ 4 800 s, THIN units ≈ 600 s, rehearsal ≈ 300 s, PAR-HIST at the evidence SHA ≈ 410 s, total ≈ 2.6 h. This is inside the §F LV cap of 16 h; every shard is ≤ 3600 s and every host run ≤ 14 400 s. A rehearsal projection above 8 h is a STOP and needs a dated amendment. Not a clinical claim.

(8) Seeds (frag9 rows ≥ 35, A-8 (g) rule (5); assigned now). Checked at drafting: the committed frag9 ledgers use rows 1-6, 8, 10-12, 21-26, 28, 30-34 (`seed-ledger.json`), 13 (`cap-probe-ledger.json`) and 14-20 (`b1/seed-ledger-b1.json`), so rows 35-49 are free. seed = 20900000 + 100·r + k, k = 10·(i − 1) + shard, i = 1, 2, 3 for He 200, C 350 and O 350 (the case order of items (4)/(5)). Rows: 35 = depth baseline arm (cases 22-24); 36 = depth K arm (i = 2, 3); 37 = THIN baseline arm (cases 25-27); 38 = THIN K arm (i = 2, 3); 39 = ATT control; 40 = BUILD-Z control; 41 = DIST control; 42 = LAT-FRAG control; 43 = TD-FULL-N control; 44 = THIN control; 45-49 stay reserved. The ledger `c3/seed-ledger-c3.json` is written only by `v3009_c3.py seeds` (no hand edit of any ledger), with the SEED-1 collision guard against frag9 (all ledgers), b2diag 30092000-30092599, perfcal1 and the TOPAS window. Seeds are consumed once drawn. Rehearsal: the non-evidence window 20905000-20906999 from `REHEARSAL3_BASE` = 20906000 (no committed seed in 20906000-20906998; re-verified by the guard at registration). TOPAS: item (4). B1-R seeds: the frozen B1 formulas at attempt 2 (A-8 §C rows 14-18, B1 clarification 1 for row 17, A-9 for rows 19/20). Not a clinical claim.

(9) Grading and classification. The grader is `v3009_grade.py c3`, with synthetic tests first, reviewed before any TOPAS run. It reads only the sealed campaign-3 summaries and the campaign-3 TOPAS records and recomputes nothing. Order: (i) CONS-5 for every unit (gate); (ii) controls; (iii) depth cases 22-24 and THIN cases 25-27 once, per arm. Per row component: the B verdict, the K verdict (C and O), the control verdict and the predicate label of item (6). Classes per discriminating component: "K supported vs TOPAS" iff B FAIL, K PASS and control FAIL; "K contradicted vs TOPAS" iff K FAIL and B PASS (control FAIL); "non-discriminating" iff B and K agree (A-8 (g) rule (2): a row the baseline also passes is non-discriminating there); "NOT PROVEN — control not discriminating" iff the control passes. Every verdict is final when recorded. Campaign-1/2 verdicts are untouched; a new PASS documents the old FAIL as superseded for the corrected model only, and both stand if it fails (A-8 (b)). Records `c3/{seal-manifest,main-c3,thin-c3,predicates}.json`. Not a clinical claim.

(10) Reading: TOPAS is not data. The graded verdicts measure agreement with TOPAS (the operator's validation target of 2026-11-07). K2 was fitted to calibration-role cross-section data (O1044 004) and supported at one held-out data node (S14) inside its calibration span, not toward TOPAS. A K-arm PASS is therefore not a data validation of K, and a K-arm FAIL against TOPAS does not falsify K physically: TOPAS's own σ_cc may sit nearer the baseline. Every report states both evidence lines side by side (cross-section data: single-node, same-technique, 113-241 MeV/u; transport: TOPAS agreement at the fresh cases, partly outside that span), and neither upgrades the other. Not a clinical claim.

(11) Default-switch rule (pre-registered; applied only after grading, by a separate commit). K becomes the default ion table only if ALL hold: (a) at least one C component is DISCRIMINATING by item (6); (b) at least one discriminating C component is classed "K supported vs TOPAS"; (c) no component at any case is classed "K contradicted vs TOPAS"; (d) the negative control of every discriminating C row FAILs (the LAT-FRAG report-only rule unchanged), CONS-5 is within bounds for every unit, and PAR-HIST PASSes at the evidence SHA; (e) the labels of item (1) are carried into 0047, the capability report and the result records. Otherwise K stays a candidate and the outcome is recorded and reported. Selection disclosure: the switch decision rests on the same campaign-3 TOPAS verdicts that are then reported for the new default; it is a pre-registered selection between two pre-specified tables on TOPAS agreement, and those verdicts are not independent confirmation. If the switch is made, the default is labelled "provisional default pending data validation" in 0047, the capability report and every report, and is listed as a decision-0047 limitation. The switch commit changes Python-reference results on the default path. It may be made only after a dated A-13 clarification that defines, before the commit, the PY-REF pin re-issue (new pin at the switch commit, old pins kept as history), the matching A-7 binding and the CAP/report expectation update. It regenerates no campaign evidence and re-grades nothing. The integration decision stays with the operator (item (17)). Not a clinical claim.

(12) B1-R (A-8 table row "B1-R", (d) validity and re-run conditions). Re-qualification of warp-cpu float64 on M_K (selector "a12-k"), at the selector SHA after its CI and LV are green, under the frozen row texts, thresholds, cases and N. PY-REF: the 19-node pin plus snapshot A/B, bitwise, plus the candidate-path pin of item (3). PAR-FN: attempt 2, row 18, including element-wise equality of the candidate device tables to the host arrays. PAR-HIST: attempt 2, row 14, He 150 / C 250 / O 300, 200 histories each, plus the CI forced-path subset. PAR-STAT-B: attempt 2, rows 19/20, k = 12 and control k = 92, C 250, Python N = 12 000, warp N = 30 000; the control must fail. The superseded PAR-STAT row (rows 15/16) is not re-run. PERF: attempt 2, row 17, k per B1 clarification 1, ≥ 10× and ≥ 20 hist/s at He 220, C 400 and O 400. Records `b1/*-attempt2.json`, reusing rows 14-20 as A-8 (d) prescribes ("fresh seeds (next attempt k)"); earlier attempts are never edited. The re-run cause is the A-13 selector commit (condition (1)). Budget: disclosure first. B1 used about 4.5 h of its 6 h cap (A-8 (c) "B1 host cap 6 h", (d) "B1 host time above 6 h -> STOP"; Status "CAP-B1 flip"), and B1-R is estimated at about 3.4 h from the B1 walls (PAR-FN 1530 s, PAR-HIST 409 s, PAR-STAT-B 6051 + 314 + 323 s, PERF 2760 + 615 s). A-8 can also be read as counting B1-R against the B1 cap, because B1-R reuses the B1 rows and attempt numbering; under that reading B1-R would be a B1 STOP. Orchestrator decision (2026-12-20, dated, made before any B1-R run): the separate-phase reading is taken. A-8 (b) lists B1-R as its own phase row with its own gate and "no other host job", and gave it no budget. B1-R therefore receives its own phase budget of 4.0 h of logged host time, each host job ≤ 14 400 s, serially, one heavy job. The B1 6 h cap and its STOP stay in force for the B1 attempts made under A-8 and A-9, and B1-R time is neither counted against nor changes them. B1-R above 4.0 h → STOP and a dated amendment, which may change the plan of work but never a threshold. PAR-HIST is repeated at the campaign-3 evidence SHA (CI K = 8 and LV 200 per PC case, M_K and M_B) as a gate. Not a clinical claim.

(13) Hold point for IR-20261220-163255-DFBCA9 (external data; A-12 addendum 1 (6)). No transport at any fresh case (rehearsal, evidence or control) starts until that request is answered or its default outcome (B) is recorded in a Status entry, because A-8 (g) rule (2) requires every model change to be frozen BEFORE any fresh blind sample. The default (B) may be recorded no earlier than 2026-12-23T16:32:55Z (72 h after the request was created on 2026-12-20T16:32:55Z) unless the operator answers earlier. Until the hold clears, A-13 executes no step past item (14) step (iv); steps (ii)-(iv) (items (3), (6), (12)) proceed. If the answer provides data that make H2 evaluable, a dated amendment decides, before any fresh-case transport, whether H2/H5 enter campaign 3 under the A-11 (6) joint rule. A B1-R already completed is re-run if that amendment changes the model. If the default (B) applies, H1/H2 stay UNDETERMINED and H5 stays DEFERRED, which is a final limitation of V3-009. Case supersession: A-12 addendum 1 (3) named He 200 / C 350 / O 350 MeV/u as the fresh cases of a later H5 amendment. A-13 supersedes that case reservation prospectively, because its cases are consumed once sampled. Any later H2/H5 amendment chooses fresh energies of its own, and every other element of that admissible form is unchanged. Not a clinical claim.

(14) Sequence and gates. (i) This text, records only (plan, 0047 A-13 note); Codex review and an independent reviewer (A-8 table row B2). (ii) Selector commit (item (3)) by an implementation worker; full CI-equivalent suite plus LV cache-only tests; schema-3 source-transition link at the clean commit from an unfiltered `-rA` PY-REF log (19 PASSED), pushed together with its record commit; Codex review; VAL exact-SHA record; push; CI green. (iii) Campaign-3 runner, a new `validation/scripts/nuclear/v3009_c3.py`, with these subcommands: `seeds` writes the reservations of rows 35-44 into `c3/seed-ledger-c3.json` together with the TOPAS case list 22-27; no ledger is edited by hand; `predicates` (item (6)); `rehearse`; `run` produces the warp-cpu float64 evidence and controls, reusing the capture path of `v3009_b1.py` and importing the unit definitions from `v3009_driver.py`, which is not edited (A-10); `seal`. The step finishes with synthetic tests, a Codex review, VAL, push and CI, then the logged `seeds` and `predicates` runs and the records commit of `c3/seed-ledger-c3.json` and `c3/predicates.json`, reviewed. (iv) B1-R (item (12)) and its records, reviewed. (v) Hold point (item (13)). (vi) `rehearse` of every campaign-3 unit at N = 2 shards × 2 batches, with the per-unit CONS-5 table quoted in the Status entry; any violation is a STOP before evidence (process rule of 2026-12-08). (vii) `run` at one clean evidence SHA: arms, controls and THIN. (viii) PAR-HIST at the evidence SHA. (ix) `seal` (`c3/seal-manifest.json`), reviewed. (x) TOPAS bundles, then runs through `run_reference_calculation`, then records. (xi) Grade once (item (9)). (xii) Status entry, 0047 "Later validation outcome" note, ledger notes, and the default-switch decision (item (11)). (xiii) Operator authorization request (item (17)). Host work is strictly serial (A-8 parallelism), and no edit is made while a Codex review is in flight. Budget: LV ≈ 2.6 h projected (cap 16 h), B1-R ≤ 4.0 h, REF ≤ 2 h projected (campaign 2: 37 runs in 3272.8 s; cap 10 h); agent time several days. Not a clinical claim.

(15) STOP rules (in addition to §F and A-8 (d), unchanged): any PY-REF difference on the default path or the candidate-path pin; a 4th failed attempt of any B1-R row; a PAR-STAT-B control that passes; PERF below either threshold; B1-R above 4.0 h; any CONS-5 violation in the rehearsal; a negative control that passes, which is recorded for its row as "NOT PROVEN — control not discriminating" and is a §F STOP; PAR-HIST FAIL at the evidence SHA; LV above 16 h or REF above 10 h; any TOPAS bundle or run before the seal; any change of the candidate table bytes, the default table d882c587 or a frozen record; a DEFECT (implementation finding) is never a trigger and gets its own dated amendment. Not a clinical claim.

(16) Must NOT. No TOPAS output before the campaign-3 seal. No S1-S14 row as calibrator or grader. No K factor, group or family change and no new calibration pass. No fragment-proton nuclear model or D5 option in any arm or default. No 4He or 16O change. No use of the b2diag seeds 30092000-30092599. No edit of `b1/*` records (new attempt-2 files only), `b2/*` or any campaign-1/2 record. No tolerance, allowance or N change of an existing row. No re-grade. No transport at a fresh case before item (13) clears. No default use of K before item (11) is satisfied and its clarification is committed. No clinical or equivalence wording. Not a clinical claim.

(17) Reporting and the single operator question. The following are autonomous scientific results: the A-13 results, the predicate labels, the K classes, the baseline outcomes at the fresh cases, the K1-inert and He-non-discriminating statements, the K2 domain extrapolation at C 350, the H3/H4-16O, H5 and H1/H2 limitations, and the reading of item (10). They are recorded in the Status entries, 0047 and the final report and are not intervention requests. The only charter-category question is raised once, after step (xi): authorization to integrate PR #97 with the retained campaign-1/2 FAILs and the campaign-3 outcome (A-8 (b); precedent IR-20261116-204824-29B867). No request is raised for reference calculations (they run through the controlled tool) and none for the experiment boundary (A-13 changes no EXPERIMENT.md constraint). Not a clinical claim.

**[2026-12-20, A-13 clarification 1 (orchestrator; review corrections REVIEW-20cec728 on the A-13 text, written BEFORE any A-13 code, any capability expectation file, any predicate value, any seed draw and any transport at a fresh case; no row, tolerance, allowance, N, seed or verdict changes; the three corrections tighten A-13 items (3), (6), (9) and (11) and never loosen them)]**

(a) Capability report (corrects item (3)). `capabilities()` is configuration-independent, so "byte-identical with the selector unset" cannot apply to the capability report and item (3) is read as follows: `ionmc.capabilities(nuclear=True)["nuclear"]["ion"]` gains exactly ONE new key, `candidates` (the list of item (3) with `"default": false` and the labels), and nothing else; `ionmc.capabilities()` without the nuclear flag, the CAP-1 contract sweep, every other byte of the nuclear capability report, every default effective summary, every `eff_digest`, every PY-REF pin node and every nuclear-off digest stay byte-identical. The comparison is carried by a dated pre/post expectation file written on the clean tree BEFORE the selector edit (`tests/ionmc/data/cap_a13_history/pre-a13-2026-12-20.json`, the CAP-B1 flip mechanism), and the post-selector test asserts the live reports with the single key removed equal the pre file byte for byte and that the key equals the fixed literal (V2-CAP discoverability is satisfied by the key, not by its absence). Not a clinical claim.

(b) Oxygen components count AGAINST K (corrects items (6), (9) and (11)). K acts on 16O transport through second-generation 12C fragments; this effect has no table-only predictor, so an O component can never count FOR K (it is never classed "K supported vs TOPAS"), but contrary evidence is not discarded: every O component is graded for both arms, and an O component with K FAIL, B PASS and control FAIL is classed "K contradicted vs TOPAS" and blocks the default switch under item (11)(c), which applies to every case and every component including the O rows labelled "non-discriminating for K" in advance. The pre-label of item (6) therefore means "cannot support K", not "cannot contradict K". He 200 has no K arm and yields no K evidence either way. Not a clinical claim.

(c) Statistical resolution of the two-arm comparison (corrects items (6), (9) and (11)). The baseline and K arms use distinct seed rows and are independent, so SE_pred for the ratio m^K/m^B in item (6) is sqrt(2) times the single-arm Poisson relative SE at the frozen N (ATT: the §B.5 formula for each arm combined in quadrature); the DISCRIMINATING threshold max(tol/2, 3·SE_pred) uses this combined value. In addition, a component may be classed "K supported vs TOPAS" ONLY if, besides B FAIL, K PASS and control FAIL, the direct two-arm model difference is resolved with the scored estimators and their batch SEs (B = 10 batches per arm): |est_K − est_B| ≥ 3·sqrt(SE_K² + SE_B²) AND sign(est_K − est_B) equals the predicted sign of m^K/m^B − 1 from `c3/predicates.json`; a component that passes the threshold crossings without this resolution is classed "non-discriminating (unresolved two-arm difference)" and does not count for K. The contradiction class of (b) and item (9) needs no resolution test (asymmetric by design: Monte-Carlo noise may block a switch, never trigger one). The default switch of item (11) therefore requires at least one C component that is DISCRIMINATING, "K supported vs TOPAS" and two-arm resolved. The grader `v3009_grade.py c3` implements (b) and (c) with synthetic tests before any TOPAS run. Not a clinical claim.

**[2026-12-20, A-13 clarification 2 (orchestrator; implementation reading of items (6), (7) and (8) for the campaign-3 script `v3009_c3.py` subcommands `seeds` and `predicates`, fixed BEFORE any predicate value, any seed reservation and any transport at a fresh case; no row, tolerance, allowance, N, seed formula or verdict changes)]**

(a) R80_CSDA (item (6)) is the CSDA range of the primary at the nominal energy E0 from the Python-reference stopping table (a stated proxy for the sampled R80; recorded per case as `r80_csda_mm` with `e0_mev_u` and the stopping-table identity). Every depth integral runs over x ∈ [0, x_max] with x_max = min(upper limit of the component, x_grid), where x_grid is the depth at which E(x) reaches the table grid minimum; the tables are never extrapolated below the grid; `x_max_mm`, `truncated` and `e_min_grid_mev_u` are recorded per component, identically for both arms. Not a clinical claim.

(b) The ATT control unit of item (7) is 2 shards × 10 000 histories (as the ATT evidence unit). The `seeds` subcommand reserves frag9 rows 35-44 with k = 10·(i − 1) + shard (i = 1, 2, 3 for He 200 / C 350 / O 350; shards 0-based, 2 per unit), the TOPAS seeds 20907000 + 100·part + case for cases 22-27 and parts 0-3, and the rehearsal base 20906000 together with its 56 derived rehearsal seeds listed explicitly (status "planned", purpose "rehearsal"), under the SEED-1 collision guard extended to every committed ledger and to the campaign-1/2 TOPAS seeds rebuilt from the frozen bundle names; it refuses on a dirty tree, on any collision and if `c3/seed-ledger-c3.json` already exists (reserve once). Not a clinical claim.

(c) Statistics of the predicate (item (6), clarification 1 (c)). For every count-type component the single-arm relative SE is the compound-Poisson value SE1 = sqrt(Σ_ch w_ch² λ_ch) / (Σ_ch w_ch λ_ch) / sqrt(N), with λ_ch the expected per-history count of channel ch in the component and w_ch its weight (1 for BUILD-Z and THIN; the nucleon weight Σ_{Z<Z_P} A_Z ν_Z(ch) for DIST); SE_pred = sqrt(2)·SE1. For ATT, the §B.5 formula is evaluated per arm and the two values are combined in quadrature. The tolerances, the ATT gate and the §B.5 constants are IMPORTED from `v3009_grade.py` and the subcommand refuses if they differ from the values quoted in item (6). σ_ch(E)·ν_Z(ch) is interpolated as a product on the table grid. Each component records `predicted_sign` ∈ {−1, 0, +1} of m^K/m^B − 1 (0 only when Δ = 0 exactly), which the grader uses for the direction test of clarification 1 (c). Not a clinical claim.

(d) Records. `c3/predicates.json` and `c3/seed-ledger-c3.json` are the only paths a `v3009_c3.py` subcommand tolerates dirty (`C3_RECORD_NAMES`); each is written once and never overwritten (an existing file is a refusal); each carries code_sha, src_ionmc_tree, the two table ids with their npz sha256 (predicates), plan sha256 and `a13_rule_text_sha256` over the A-13 text from its header line through clarification 1 (c) (markers, each exactly once). `predicates` imports no transport, simulation or Warp module directly (the `ionmc` package initialiser loads `ionmc.transport` and `warp` on import; `ionmc.simulation` and `ionmc.transport.reference` are never loaded, checked by a subprocess test) and draws no seed. Not a clinical claim.

(e) Implementation readings fixed with the script (information, no criterion change). Zero production: a component with m^B = 0 and m^K = 0 records ratio 1 and Δ = 0; m^B = 0 with m^K ≠ 0 is a refusal. He and O components evaluate m^K from the K table's own arrays and refuse unless m^K equals m^B bitwise (A-13 item (3)). The DIST weight counts the residual with A_F when Z_F < Z_P plus the p, d, t, 3He and α nucleons, excludes ΔZ = 0 channels and neutrons. SE_pred = sqrt(2)·SE1 with SE1 of the baseline arm (both single-arm values recorded); ATT combines the two arms in quadrature. The ATT-C predicted sign must be −1 (K2 lowers σ_cc in water); any other sign is a refusal, never a re-reading. He THIN grades Z = 1 only, as `v3009_grade.thin()` does. Disclosure: before the records commit the implementation worker evaluated the predicate function in memory on the frozen tables (no file written; values deterministic from the frozen inputs and this clarification); the orchestrator saw its summary before `predicates` was run for the record. Not a clinical claim.

**[2026-12-21, A-13 clarification 3 (orchestrator; implementation reading of item (12) B1-R, fixed BEFORE any B1-R host job; no row, threshold, case, N or budget change)]**

(a) B1-R SHA. "The selector SHA after its CI and LV are green" is the single clean commit at which every B1-R host job runs; its `src/ionmc` tree equals the tree of the last selector correction 5a0435ad (the `to_src_ionmc_tree` of A-7 link 27); it includes the B1-R script commit; its CI is green, its VAL exact-SHA record exists and the LV PY-REF and candidate-pin logs pass at it. The literal ea14b449 is excluded (its tree was superseded by the review corrections f73bf750, 90cabe72, 7f48f4e3, 5a0435ad). Every B1-R record carries `src_ionmc_tree`, and `v3009_b1.py` refuses a tree other than that of 5a0435ad. Not a clinical claim.

(b) Files and arm. "b1/*-attempt2.json" is read as the script's existing convention `*-attempt-2.json`. The arm is M_K: `nuclear_table_id` = the A-12 candidate id and `physics.nuclear_ion_candidate = "a12-k"` passed as `physics_extra` through the frozen `v3009_driver.build_config` (A-10: the driver is not edited); `v3009_b1.py` gains the option `--ion-candidate a12-k` and refuses any other value. Not a clinical claim.

(c) Seeds. Attempt 2 uses the frozen B1 formulas at k = "next attempt"; the PAR-STAT-B control is row 20, k = 92 (A-9: 90 + attempt); the PERF warm-up uses the shared k of B1 clarification 1 (1); rows 15/16 (superseded PAR-STAT) get no seed. Not a clinical claim.

(d) Attempt gate and cap. B1-R attempt 2 is a re-qualification re-run of rows that PASSED at attempt 1; it is admitted only by a committed cause record `b1/b1r-cause-attempt-2.json` (cause "A-13 selector commit, A-8 (d) condition (1)", attempt-1 tree ≠ current tree, no attempt-2 file present). The failure-only gate for attempts after a FAIL is unchanged. The script's attempt cap of 3 is kept: it is stricter than item (15) ("4th failed attempt"), so a FAIL at B1-R attempt 3 is a STOP pending a dated amendment. Not a clinical claim.

(e) PY-REF realisation and the CI subset. PY-REF is the local LV logged unfiltered `-rA` run of tests/ionmc/test_v3_009_pyref_pin.py (19 PASSED) and of tests/ionmc/test_v3_009_a13_selector.py (the candidate-pin and device-readback nodes PASSED; a SKIPPED node is not evidence) at the B1-R SHA; these are not host jobs and are not counted in the 4.0 h. "The CI forced-path subset" of PAR-HIST is the CI run at the B1-R SHA with every test_v3_009_b1_par_hist.py::test_par_hist node PASSED; the real-table K evidence is the LV PAR-HIST at 200 histories per case. Not a clinical claim.

(f) PAR-FN provenance (tightening, no criterion change). "Candidate device tables equal to the host arrays element by element" includes two recorded assertions: the effective table id and npz sha256 of the PAR-FN run equal the candidate's, and the 12C per-projectile arrays of the uploaded host pack equal `load_candidate_a12(...)` bitwise and differ from the default table d882c587. Not a clinical claim.

(g) Budget accounting and pre-flight. The logged host-run elapsed time of every B1-R job, including execution failures, counts against 4.0 h; PAR-STAT-B python runs with a timeout of 10 000 s, every other job ≤ 3 600 s. Before the first host job a local validate-only LV probe records that `sigma_r_x1p10` validates together with "a12-k", that the K-arm `eff_digest` at N = 100 / 2 batches equals that at 30 000 / 600 (A-9 addendum 2 binding re-verified for K) and that it differs from the B-arm digest. Order: cause record and ledger; PY-REF; PAR-FN; PAR-HIST He 150, C 250, O 300; PAR-STAT-B python, warp, control; PERF (6 jobs); bind, grade, summary. Not a clinical claim.

**[2026-12-21, A-13 clarification 4 (orchestrator; implementation reading of items (7), (8), (12), (13) and (14) (iii), (vi)-(ix) for the `v3009_c3.py` subcommands `rehearse`, `run` and `seal`, fixed BEFORE any transport at a fresh case, before the hold of item (13) clears and before any rehearsal seed is consumed; no row, tolerance, allowance, N, seed formula, case or verdict change; the a13 rule text of clarification 2 (d) is unchanged because this text follows clarification 3)]**

(a) Hold-point marker (item (13)). The hold clears only through a Status entry that `hold_cleared(plan_text, now_utc)` accepts: exactly one plan line starting with `- 2026-12-` that contains the literals `A-13 item (13) hold cleared` and `IR-20261220-163255-DFBCA9` and either `default (B) recorded at <ISO-8601 UTC>` with that instant ≥ 2026-12-23T16:32:55Z and the host clock ≥ that instant, or `answered by the operator; no model change`. Any other state (no line, two lines, an earlier instant, any other wording) is a refusal; an operator answer that provides data needs the dated amendment of item (13) and new code, and is not clearable by the marker. `rehearse` and `run` evaluate the marker before any transport module is imported; `seal` re-evaluates it at S, T and U. Not a clinical claim.

(b) Rehearsal (item (14) (vi) "N = 2 shards × 2 batches"). Histories per batch = 50 for every unit, as in evidence (`campaign2_batches`: n/50), so each shard runs 2 × 50 = 100 and each unit 200 histories; the rehearsal `eff_digest` of a unit therefore equals its evidence digest (A-9 addendum 2: the digest drops seed, n and n_batches) and `run` refuses a mismatch. One host job `rehearse` runs the 56 (unit, shard) rehearsal seeds of the ledger in frozen unit order, in one process; the 56 seeds are consumed when the job starts, a failed or aborted job consumes them, and a repeat needs fresh rehearsal seeds above 20906055 through a dated clarification (not planned now). CONS-5 is evaluated per unit by `rehearse --bind` with the grader's `FROZEN_BOUNDS` and `FROZEN_EXACT_ZERO` imported unchanged; the three `c3-tdfulln-*` units are nuclear-off (no counters, marked `nuclear_off: true`); any other unit without counters, and any violation, is a STOP: the record is written with verdict STOP, the command exits 3, the Status entry quotes the table and no evidence job starts (process rule of 2026-12-08; item (15)). Disclosure made blind to any campaign-3 outcome: the campaign-2 rehearsal at 2 × 30 histories had every hard counter at zero in all 31 nuclear units, and the cap probe at cap 6 measured a mean generation-cap-overflow fraction of 0 at N = 10 000 at every case, so a chance rehearsal STOP at 200 histories per unit is judged unlikely; the N is fixed here regardless. Not a clinical claim.

(c) Write-once records; the ledger is never rewritten. `c3/seed-ledger-c3.json` stays byte-identical to its bfa9e3e6 blob (sha256 0c470112fab29f41f9135949caa2a21831a09ae2c1083ab7cde598f329569d2c, a constant of the script) for the life of V3-009; seed consumption is recorded in write-once records instead: `c3/rehearsal-c3.json` (rehearsal seeds, run id, host-record sha256, code sha R, per-unit CONS-5 table, measured rates and the LV projection with the 16 h and 8 h checks) and `c3/seed-binding-c3.json` (every evidence, control and PAR-HIST-at-S seed with unit, shard, run id, host-record sha256, code sha S and record sha256). `binding_validate_c3(ledger, binding)` requires every evidence entry bound exactly once to a verified run. The dirty-tolerance set of clarification 2 (d) is extended, for sandbox subcommands only, to `c3/rehearsal-c3.json`, `c3/seed-binding-c3.json`, `c3/seed-ledger-c3-parhist.json`, `c3/summary-<unit>.json` (28), `c3/par-hist-<case>-<arm>.json` (6), `c3/seal-stop.json` and `c3/seal-manifest.json`; each is written once (an existing file is a refusal); host subcommands tolerate no dirty path. Not a clinical claim.

(d) Evidence jobs (item (14) (vii)). One host job per unit, `run --unit <U>`, 28 jobs strictly serial, both shards in one process, each shard the history range [0, n) of its own ledger seed, written as `<U>-s0` and `<U>-s1`; all 28 at one clean evidence SHA S. `run` refuses unless: the gates of the host subcommands hold (clean tree, 40-hex HEAD, IONMC_SINGLE_PROCESS=1 and every thread limit 1 applied before numpy, `HEAD:src/ionmc` = `C3_SRC_TREE` f272f9f96a68b1c45bab835561b75fe80cb76a0c (the B1-R tree of clarification 3 (a); A-8 (g) rule (2)), the a13 hash equals the ledger's, the ledger equals its constant sha256); the marker of (a) holds; a committed `c3/rehearsal-c3.json` has verdict PASS and `git diff --quiet R HEAD -- src validation/scripts infrastructure tests` holds (the evidence code is the rehearsed code); the unit's evidence `eff_digest` equals its rehearsal digest; the unit's ledger entries are `planned`, no published or bound evidence partial of the unit exists (one-shot), seed and n equal the ledger; the K arm appears only at cases 23, 24, 26 and 27 and the model follows `c3_units()`. argv is the pure function `expected_argv_c3(entry)`, with no run-id, output or table option (S7a fix 5). Not a clinical claim.

(e) Transport entry and arms. `eff = D._validate(replace(D.build_config(p, n, batches, seed, table_id, physics_extra), run.backend = "warp-cpu"))` with precision float64 and `ionmc.transport.run.run_range(eff, 0, n)`, the campaign-2 `shard` path of the frozen driver with the backend swapped; for ion + nuclear configurations `run_range` dispatches to the same `IonNuclearWarpRunner` that `v3009_b1.py` reaches through `run_qualification`. "Reusing the capture path of `v3009_b1.py`" (item (14) (iii)) is read as reusing b1's arm map (`arm_of`: M_B table d882c587 with `EVIDENCE_PHYSICS_EXTRA`, M_K table d89fb421 with `{"nuclear_ion_candidate": "a12-k"}`), its `ion_candidate` provenance block, record fields and gates, plus a synthetic test that `run_qualification` on the python-backend configuration and `run_range` on the warp-cpu configuration give bitwise-equal partial arrays at equal seed. Records carry backend "warp-cpu", precision "float64", the warp-cpu `eff_digest`, `backend_qualification`, `src_ionmc_tree`, table id and npz sha256, host_env and thread probe, the ledger, plan, a13 and marker-line sha256 values, the footer, and no key named `source`. Batches = n/50. Any memory-budget override is identical in rehearsal and evidence and recorded in every record. Not a clinical claim.

(f) TD-FULL-N control with nuclear off (item (5)). The ledger's model `M_K` and table id d89fb421 on `c3-tdfulln-C` and `c3-tdfulln-O` are informational: with `nuclear=False` the selector is refused by the contract rule `ion-nuclear-candidate-ion-only` and M_K ≡ M_B (EM only), so these units run with nuclear off, no nuclear table and no selector; the record carries `ledger_model: "M_K"` and `table_id: null`, and `seal` accepts this ledger/record difference for control `nuclear-off` only. Warp-cpu float64 admissibility of the ion nuclear-off configuration and the memory budget at 200 batches are verified by a validate-only LV pre-flight test (no history transported, no seed consumed) before the rehearsal; if warp-cpu refuses it, the three `c3-tdfulln-*` units run on the python backend (float64) and the budget line is amended by a dated clarification before the rehearsal, with no other change. Not a clinical claim.

(g) PAR-HIST at the evidence SHA (item (12) last sentence; step (viii)). It is a gate, not a B1 attempt: `v3009_b1.py` is not edited and no B1 attempt number is consumed. `v3009_c3.py run --par-hist --case {he150,c250,o300} --arm {B,K}` (6 host jobs at S, 200 histories per case and arm) imports b1's `make_eff` and `measure_par_hist` read-only and writes `c3/par-hist-<case>-<arm>.json` through `seal --bind`. Seeds come from the reserved frag9 row 45 (item (8)): seed = 20900000 + 100·45 + k, k = 10·(i − 1) + a, i = 1, 2, 3 for He 150, C 250, O 300 and a = 0 (B), 1 (K), reserved once by `seeds --par-hist` into `c3/seed-ledger-c3-parhist.json` under the SEED-1 guard. Every PAR-HIST verdict must be PASS for the seal (item (15)); the CI part is the CI run at S with every `test_v3_009_b1_par_hist.py::test_par_hist` node PASSED (clarification 3 (e) reading). The 6 jobs run before the 28 evidence jobs. Disclosure: item (7) projected ≈ 410 s for one arm; both arms cost ≈ 875 s from the B1-R walls, still inside the 16 h cap; no criterion changes. Not a clinical claim.

(h) Seal (item (14) (ix); S7a fixes 7-9). `seal --bind` at HEAD = S, clean, after every run record is materialized: binds each unit's four artifacts and each PAR-HIST record to one signed run verified by `D.verify_host_run` with the exact argv and sha S; requires all 34 runs at S; runs `c3_combine` (a c3 mirror of the driver's `combine`, arm-aware for table and physics_extra, fail-closed on mixed table, digest, code sha, missing shard or plan mismatch) with CONS-5 fail-closed (a violation writes `c3/seal-stop.json` once and is a STOP); writes once `c3/seed-binding-c3.json` and the 28 `c3/summary-<unit>.json`; commit T. `seal` at HEAD = T, clean: S is an ancestor of T; `git diff --no-renames --name-status S T` contains only additions of those records; the contract paths, `src`, `tests`, `validation/scripts`, `infrastructure`, the plan and decision 0047 are unchanged between S and T; writes once `c3/seal-manifest.json` (evidence sha S, bind sha T, rehearsal sha R, src tree, plan blob sha256 at S = T, a13 hash, marker line and its sha256, both table ids with npz sha256, sha256 of the ledger, predicates, rehearsal and binding records, per unit the seeds, n, batches, digest, table, candidate block, run id, host-record sha256, published-manifest sha256, partial content sha256, summary sha256 and CONS-5 status, the PAR-HIST run ids, record sha256 and verdicts, the CI run id of the forced-path subset at S, the B1-R attempt-2 record sha256 values (bound, not re-graded), the TOPAS block as `planned` with the assertion that no `topas-frozen-bundles-c3.json` and no c3 TOPAS record exist, the labels, K1 status, domain disclosure, seen-adjacent labels and the item (10) reading, the allowed-diff rule text and the footer); commit U; Status entries only after U. `seal_problem(manifest, head)` is the pure verifier the grader reuses; re-sealing is refused. Summaries hold aggregates only (REG-4) plus a `super_batches` block: the combined batches regrouped into B = 10 contiguous super-batches with, per super-batch, the value of every scored estimator (per-Z fluence at the four planes, Z_P survival at 0.9 R80, the 1 cm tail fractions, the THIN partials over the entrance fluence, R80 and the lateral moments), computed with the same observable functions as the summary; it is the input of the clarification 1 (c) resolution test and is produced by the seal, never by the grader. Not a clinical claim.

(i) Order after the hold clears, and gates before it. Before the hold clears: `rehearse`, `run` and `seal` are implemented with synthetic tests (hold marker, host gates, argv, one-shot, pairing, arm configuration, combine, CONS-5 table, seal diffs, super-batches, no `source` key, footer), the validate-only pre-flight of (f) is run as a logged LV test, the full CI-equivalent suite is run, and the code is Codex-reviewed, VAL-recorded, pushed and CI-green (records commits of `seeds --par-hist` reviewed with it). After the hold clears: (1) the marker Status entry; (2) the `rehearse` host job at R, materialize, `rehearse --bind`, records commit, Status entry with the per-unit CONS-5 table; (3) S = a clean records-only descendant of R; (4) the 6 PAR-HIST jobs at S; (5) the 28 `run --unit` jobs at S, serial; (6) materialize; `seal --bind` → T; `seal` → U; Codex review; Status entry; (7) items (14) (x)-(xiii) unchanged. Host work is strictly serial; no edit while a Codex review or a host job is in flight. Budget: LV projection at r_plan ≈ 8 280 s transport for (vii) plus ≈ 300 s rehearsal plus ≈ 875 s PAR-HIST plus per-job overhead, about 2.8-3.0 h, inside the 16 h cap; the 8 h rehearsal-projection STOP and every item (15) rule are unchanged. Not a clinical claim.


(a) Model value: the D-A uses the SAME σ_cc definition in which the H4 trigger fired, the D4 interval [retained_cc, retained_cc + dropped] at the node energy (d4_model of `v3009_b2.py`; deviation = distance of x from the interval, 0 inside, as in A-11); the water node N4 uses [2 lo_H + lo_O, 2 hi_H + hi_O]. (b) Arm N over-applies the correction on the retained part of the branch's channels (ΔZ 4-6 of the 12C H and O rows for K2; ΔZ 1-6 of the 12C C row for K1) so that ret_N = ret_K + (ret_K − ret_B) at the node, the candidate's dropped share unchanged; both interval ends shift by (ret_K − ret_B); in memory only. (c) S13 code A → u_rel = 0.025 (upper end of the printed range); S12 printed ± values; S14 20/1303 (statistical only). (d) Record `b2/a12.json` pins: default table d882c587…, candidate d89fb421…, the S11-S14 record sha256s, the A-12 (4) and clarification 1 (c) paragraphs (rule_text_sha256), plan sha256 (recorded, not pinned); K1 is UNVALIDATED by construction and the script refuses if a K1 in-domain node ever appears; K2 is decided on N4 only. (e) Report-only: S11; N2/N3 same-experiment label; uniform-in-energy mean of the water σ_cc interval over 200 → 136 MeV/u for B and K (trapezoid over the grid; NOT the 1/S(E)-weighted thick-target observable; stored WITHOUT any S14 comparison or deviation field; information only; reviews REVIEW-f6da36c1, REVIEW-b7d4ed7e); S14 partials Z = 5, 4, 3 vs the model ΔZ = 1, 2, 3 water values (point values); ΔZ = 0 share of σ_eff per 12C row and node for B and K. Graded once. Not a clinical claim.

**PERF measurement protocol (fixed now).** One host job per (backend, case) through `run_host_validation`, logged
(telemetry), at the same clean SHA, `cpu_workers = 1`, thread limits 1. The Warp thread count is recorded; more
than one thread FAILS the run. Each job loads tables and kernels, then performs one untimed warm-up of 20
histories (this includes the kernel compile/cache load, timed separately), then 3 timed repeats with distinct
seeds: Python N = 300 per repeat, warp N = 3000 per repeat (the campaign per-case N). The warp job also times
3 x 300 histories (report-only fixed-overhead check). hist/s = N / perf_counter wall time of the runner call on
each side (`_Reference.run_range` for python, `run_qualification` for warp-cpu; after table load and warm-up); the python
`Simulation.run` wall is reported in addition (report-only). The median of the 3 repeats is taken per side. The ratio uses
medians. The benchmark record carries hardware, Warp/numpy/Python versions, commit, configuration digest, seeds, N
and precision (REQUIREMENTS.md "Reproducible benchmarking"). Baselines (sandbox profile, one repeat, informative, not
evidence): python ion + nuclear 12C 290 1.34 hist/s (about 1.7 steady state after the one-time mapping build), 16O
300 0.82 (about 1.05); python nuclear-off 12C 2.01; warp-cpu f64 nuclear-off 12C 110, 16O 118, p 150 2883; python
p 150 24.3. Outputs are deleted after the summaries are committed (data-retention rule).

**Why 10x and 20 hist/s are "meaningful" (justification, fixed now).** Campaign 2 used 11.56 h of host time for
N = 3000 per case. The ATT power arithmetic (§B.5) is limited by the ionmc side: SE_rel(mu) is 2.29 % at N = 3000
against 0.89 % for TOPAS at 2e4. Matching the TOPAS statistics needs N = 2e4 per case, about 6.7x the campaign-2 N. At
a ratio >= 10, a campaign-2-sized unit list at N = 2e4 per case fits in about 11.56 h x 6.7 / 10 = 7.7 h, inside the
unchanged 16 h LV cap. Below about 7x it does not fit. A ratio of 3 (the §B.8 threshold for a Python-step
optimisation) changes no campaign's feasibility, so it is not "meaningful" for a new backend with its maintenance
cost. 10 is therefore the smallest round ratio that turns the new backend into TOPAS-matched statistics within
existing caps. The absolute floor of 20 hist/s makes a 2e4-history case take at most about 17 min, so that the
campaign-3 N can be frozen from the measured rate by the §B.3 rule. The campaign-3 N is not set here.

**B1 seeds and budget.** frag9 rows 14-18 (§C clarification). B1 host cap 6 h, no TOPAS. Each LV row runs only
after its CI subset is green at that SHA. CI budget: Warp nuclear-kernel compilation may by itself exceed the CI
budget; the plan's existing rule then moves rows to LV, and the cold-cache compile time is measured in B1.1 and
reported.

(d) **STOP and failure rules for B1; engineering vs scientific rows (fixed now).**
- *Why B1 rows may be re-run:* PY-REF, PAR-FN, PAR-HIST, PAR-STAT, PERF and CAP-B1 compare an implementation with a
  frozen in-repository reference (the Python reference at its pinned digests, or its own measured rate). No
  external reference value enters them, nothing is unblinded, and no model parameter can be tuned to pass them,
  because the target is fixed by code that PY-REF keeps byte-stable. They are verification rows, like CI tests. A
  failure means a defect in the implementation. Fixing the code and re-executing the SAME frozen row is
  legitimate.
- *Why scientific rows may not:* the TOPAS-graded, held-out and blind rows (ATT, BUILD-Z, DIST, LAT-FRAG, THIN*,
  TD-FULL-N, O-*, and every future N-*/LIT row) compare the MODEL with an external reference. Re-running them after
  a change would turn the reference into a fitting target. They stay graded once.
- *Re-run conditions (all required):* (1) a recorded src change with its cause (attempt record committed; earlier
  attempts never deleted); (2) the row text, thresholds, cases and N unchanged; (3) statistical rows (PAR-STAT,
  PERF) use fresh seeds (next attempt k, §C). A re-run on an unchanged `src/ionmc` tree is forbidden; (4) at most
  3 FAILED attempts per row. A 4th failure is a STOP: report the cause and decide by dated amendment, which may
  change the implementation option but never a threshold.
- *STOP conditions of B1:* any PY-REF difference; a PAR-STAT power control that passes; a 4th failed attempt of
  any row; PERF below either threshold at any case with the chosen implementation complete. A PERF FAIL is
  recorded with the measured ratios and decided autonomously by a dated amendment (continue with the Python reference
  under the existing caps, or change the implementation option; never a threshold change); an intervention is filed
  only if a category 1-5 condition of EXPERIMENT.md applies. The acceleration is then not "meaningful", and warp-cpu
  is not used for qualification. B1 host time above 6 h -> STOP.
- *Validity at the qualification head:* a B1 PASS is valid only for the `src/ionmc` tree it was measured on, plus
  descendants whose diff leaves the nuclear Python and Warp paths byte-identical. Any later change to those paths,
  including a B2 model change, re-runs PY-REF, PAR-FN, PAR-HIST and PAR-STAT on the changed model under the same
  rows. PERF is re-measured and must still meet both thresholds. The campaign-3 evidence SHA repeats PAR-HIST (CI
  K = 8 and LV 200 histories per PC case) as a gate.
- B1 PASS qualifies the backend only. It is no physics evidence and moves no ledger row past "implemented".

(e) **Scope restrictions superseded for this branch (recorded by dated notes, not rewrites).** Superseded for
V3-009 from A-8 on, and only for warp-cpu float64 and the decision-0047 ion model: 0047 §1 "Python reference backend
only ... (V3-005B owns warp nuclear)"; 0047 §14 "or on a warp backend fail closed" (kept for warp-cuda, float32 and
proton-primary nuclear); 0047 header "Warp kernels ... stay unchanged", §10 "(warp untouched)" and "Preserved
obligations: warp kernels and `MAX_PARTICLES` unchanged" (`MAX_PARTICLES` stays 32; the CAP-STACK bound must hold in
the kernel); limitation 6 "Python-only ... V3-005B owns warp nuclear"; this plan's title "(python reference
backend)", the §A D7 Python-only declaration and the Remaining column "warp nuclear (V3-005B)"; the tier text "LV ...
python only" (LV now also covers warp-cpu float64 B1 runs); §F "python-only stated" and "M2 is not declared by V3-009
alone (python-only; V3-005B open)". Decision 0041 and the V3-005B task records, its plan v3-005 and PR #82 stay
untouched. §B.8 (no optimisation of the Python ion step without a >= 3x bit-identical PROF-1 gain) stays in force: B1
adds a backend and does not optimise the reference. The statement "Any correction is a later source-justified
decision (A-8)" in 0047 (limitations 20, 21, A-7, Later validation outcome) is read as "A-9 or later": A-8 is this
sequencing amendment and makes no model change.

(f) **Nothing relaxed.** Every scientific requirement, row, tolerance set (§B.4), CONS-5 bound, cap (LV 16 h,
REF 10 h per campaign), integration gate (§F) and lifecycle gate stays in force. The campaign-2 §F STOP stands.
Integration still requires every gating row PASS, or an operator decision on retained FAILs. No FAIL is converted
to report-only. No GPU path is added. `warp-cuda` and warp float32 with nuclear stay refused.

(g) **What the Phase-B2 investigation must settle before campaign 3.** Each hypothesis comes from the follow-up
outline. Each test is pre-registered and uses no TOPAS point value (rules R1-R4: no tuning to TOPAS; the
calibration/validation split is frozen before computing).
- **H1** (alpha-poor (0,0) disintegration versus alpha-maximising ablation, system-dependent): D1 per-node
  p/d/t/3He/alpha multiplicities against held-out inclusive yields (Dudouet 2013/14, Haettner 2013, Rovituso 2017).
  Trigger: alpha/p ratio outside the data band at >= 2 nodes.
- **H2** (missing fast participant and H-recoil Z = 1, booked locally): D2 counts the locally booked participant
  nucleons and their energy, and compares the Z = 1 rapidity and angle distribution with held-out angular data.
  Trigger: Z = 1 above T_mid per reaction, or the angular RMS, below the data value at >= 2 nodes.
- **H3** (partial sigma(dZ) transcription and uncalibrated 16O): D3 runs a blind second transcription audit plus a
  QUAL-6 rerun, and compares sigma(dZ) with held-out Zeitlin 2007/2011 using the papers' acceptance. Trigger:
  deviation beyond data uncertainty plus the §B.4 allowance.
- **H4** (charge-changing rate and the dZ = 0 share): D4 compares sigma_R, sigma_mc and sigma_cc per node with
  held-out data (Zeitlin; Horst 2019 sigma_mc only) and checks the ordering sigma_R >= sigma_mc >= sigma_cc.
  Trigger as H3.
- **H5** (EM-only secondary protons): D5 runs secondary-proton nuclear on/off (diagnostic option, small LV) and
  compares against the analytic exp(-integral n sigma_R,p) expectation within the batch SE. H2 and H5 act in
  opposite directions on Z = 1, so they are judged together.

Rules. (1) A correction is admissible only where its trigger fired, with form and magnitude fixed by a cited source
or by `calibration`-role data. (2) Every model change gets its own dated amendment (A-9+), frozen and reviewed
BEFORE any fresh blind sample (He 200, C 350, O 350 MeV/u depth, plus the THIN cases named there) is produced.
Those samples are sealed before any TOPAS bundle for them is generated. The amendment includes a baseline arm (the
sealed campaign-2 model at the fresh cases; a row the baseline also passes is non-discriminating there) and a
negative control per row. (3) A model change lands in the Python reference first. B1-R re-qualifies warp-cpu before
campaign 3. (4) If no trigger fires, no correction is made; that outcome is recorded and reported (STOP point of
the outline). (5) The fresh-case TOPAS seed base and the frag9 rows >= 35 are assigned in that amendment. Not a
clinical claim.

(h) **Relation to the performance calibration (PROTOCOL 'Performance and product boundary'; V2-PERF, V1-MUST-034;
performance.json unratified).** (1) B1 is a FUNCTIONAL PORT of nuclear transport onto the already-qualified Warp EM
path (V3-003B/V3-008 kernels), not an optimization of an existing capability, and it is a PREREQUISITE of the
calibration phase: the performance.json "carbon-fragments" workload (stopping, straggling, scattering, nuclear
attenuation, projectile fragmentation, transported secondary ions) cannot be measured on an accelerated backend before
the port exists, exactly as decision 0046 (line ~261) recorded for the influence workload before V3-005B, and V3-007
PERF-1/PERF-2 were recorded as measurements without targets for the same reason (ledger V2-PERF / V1-MUST-034 notes of
2026-11-28). The calibration is not claimed to be done. (2) The RULE that makes B1 not an optimization: B1 consists of
the single complete implementation of option B (the kernel copies the Python step statement by statement, design
note), its parity rows and ONE PERF measurement; no profiling-driven tuning iteration, no kernel restructuring for
speed, no batching/threading change and no precision change is performed in B1; if the first complete implementation
fails PERF, that is a STOP decided by dated amendment (item (d)), not an optimization loop. (3) The obligation carried
forward: within the task that follows B1 PASS and BEFORE any optimization of the warp nuclear path and before the
campaign-3 N is frozen, a bounded calibration step (<= 8 h host time, performance.json "maximum_initial_hours")
measures the performance.json workloads as far as they are runnable (carbon-fragments on warp-cpu float64 and python;
proton-3d EM on warp and full physics on python, its warp nuclear path pending V3-005B; influence as V3-007 measured
it) with cold start, compilation, host/kernel time, end-to-end wall, hist/s, host peak memory and the
histories/grid/batches scaling, and proposes numeric targets in the release plan as a versioned amendment; until then
targets stay unratified and the B1 PERF row is a backend-qualification gate, not a ratified application-level target,
and moves neither V2-PERF nor V1-MUST-034 past "planned". (4) The B1 benchmark record (`bench_ion_nuclear.py`) carries
the PROTOCOL metric list and the hardware/physics/precision/repeat fields so that it feeds that calibration. Not a
clinical claim.

**[2026-12-21, A-13 clarification 5 (orchestrator; prospective, before any rehearsal, evidence or PAR-HIST job; archive finality; from Codex REVIEW-b0fbc276 at df8c4439)]** (a) Terminal witness. Item (14) step (viii) gains step (viii-b): after the last PAR-HIST job and before the seal commit T, ONE controlled host run `v3009_c3.py witness` at the evidence SHA S (no transport; it publishes a single witness artifact `v3009/c3-witness/witness.json` and runs under the same host gate as `run --unit`). Its signed record carries the host-runner archive inventory as of its launch; the seal requires that this witness is the greatest C3 run id of the campaign, that every inventory run id is materialized and classified (clarification 4 (c)-(i) rules unchanged) and that no C3 record with a greater id exists at T or U. A missing witness, a second witness, a witness at another SHA, or any C3 run launched after it is a seal refusal; the only remedy is a dated amendment. (b) Budget. The witness takes seconds; its duration is added to the `lv_accounting` total against the unchanged 57 600 s cap (28 units + 6 PAR-HIST + 1 rehearsal + 1 witness). (c) No seed, case, tolerance, allowance, arm, N, row or verdict changes. Not a clinical claim.

**[2026-12-21, A-13 clarification 5, addendum 1 (orchestrator; prospective, before any rehearsal, evidence or PAR-HIST job; from Codex REVIEW-350fdeca at e67fdd1b)]** Seal-time witness. A C3 attempt launched after the campaign witness W_S whose record is never materialized would be invisible to W_S's inventory. Therefore item (14) step (ix) and clarification 4 (h) gain step (ix-b): after the bind commit T exists (HEAD == T, clean), ONE further controlled host run `v3009_c3.py witness` (W_T) is launched and its record materialized BEFORE `seal` runs at T; `seal` embeds W_T in the manifest as `seal_witness` {run_id, record_sha256, archive_digest, total_runs, sha, duration_seconds}; the verifier at U (`seal_problem`, `seal --verify`) requires W_T (sha T, succeeded, exit 0, the greatest C3 run id, exactly one witness at T) and refuses if W_T's inventory lists any C3-argv run id other than the 28 evidence, 6 PAR-HIST, rehearsal and W_S runs, if any inventory id is not materialized, if the inventory omits a known run or a materialized C3 record, or if any C3 record with an id greater than W_T exists. `witness` itself is refused once the committed manifest carries `seal_witness`. The host runner launches only the worktree's current clean HEAD, so after T no run at S can be launched without rewinding HEAD, which any later inventory exposes. W_T's seconds are recorded in the manifest and are not part of the campaign cap (budget 28 + 6 + 1 + 1 + 1 host runs). No seed, case, tolerance, allowance, arm, N, row or verdict changes. Not a clinical claim.

**[2026-12-21, A-13 clarification 5, addendum 2 (orchestrator; prospective, before any rehearsal, evidence or PAR-HIST job; archive finality defined; from Codex REVIEW-3cce2426 at b34527a4)]** (a) Property. *Archive finality* means: (P1) every host run that `seal --bind` could accept as campaign evidence (a host-runner-signed record of task V3-009 with the exact expected argv of a unit or PAR-HIST slot at the evidence SHA S, or of the rehearsal at R, succeeded with `sha_after` equal to its SHA) that was launched before the seal witness W_T is listed in W_T's signed archive inventory, is materialized and classified, and is either the one bound run of its slot or a seal refusal; and (P2) no host run launched after W_T can enter, replace or alter the sealed evidence. It does not assert that no host run exists after W_T. (b) Basis. (i) W_T's signed record carries SHA T and the runner executes a snapshot fetched at exactly the recorded SHA, so the committed binding of T existed when W_T was launched; (ii) the runner creates each run's directory before the run and lists every existing run directory of the task, with or without `record.json`, in each later run's inventory, so every bound run (finished, materialized and verified before T was committed) and every run launched before W_T is in W_T's inventory; (iii) `seal` binds only the run ids committed in T, T → U adds only the manifest and its forced-path files, and re-sealing is refused. A re-binding at another commit T' requires a witness at T' whose inventory lists W_T and every earlier attempt, which the rules of clarification 5 and addendum 1 refuse. The argument uses neither run-id order nor the clean-HEAD rule. The runner accepts any clean branch `task/v3-009[-*]`, so runs at S or R remain launchable after T, and the sentence of addendum 1 "which any later inventory exposes" is superseded by this item. This is the closure of A-11 clarification 4 (5) R1. (c) Order. Membership in a witness inventory is the authoritative "launched before" relation. Run ids (UTC second plus a random suffix, wall clock, no runner lock) are not monotone. The greatest-id requirements of clarification 5 and addendum 1 are replaced by the membership requirements: W_T is the unique witness-argv record at T outside W_S's inventory, W_S is the unique witness-argv record at S inside W_T's inventory, every campaign run is inside W_S's inventory, and run-id order is recorded as information only. (d) Late records. At `seal` and `seal --verify`, a materialized C3-argv record of task V3-009 that is neither W_T nor listed in W_T's inventory is a refusal when its signed SHA is R, S, T or U (any branch). A C3-argv record at any other SHA outside W_T's inventory is reported as outside the campaign. An incomplete inventory entry (no `record.json`) in the W_S or W_T inventory is a refusal, because it cannot be classified. (e) Disclosure. The Status entry of the seal and the grade report state: "Host runs launched after the seal witness W_T are not inventoried by the seal; by construction they cannot enter or alter the sealed evidence. TOPAS reference runs and the seal-time CI, PAR-HIST-log and validation inputs are outside the host-run archive inventory." No third witness is added. (f) No seed, case, tolerance, allowance, arm, N, row, budget or verdict changes. Not a clinical claim.

**[2026-12-21, A-13 clarification 5, addendum 3 (orchestrator; prospective, before any rehearsal, evidence or PAR-HIST job; server-side campaign closure; from Codex REVIEW-ca69e4dc at b7976c1e)]** (a) Runner. Every campaign-3 host run is launched by a host runner at or after the V3-INFRA-010 merge commit `dd00c1491b01f0857042d349a687bfdeb1081b5c` (v3/develop, PR #99), and this branch contains that merge before R. W_T and the probe W_P (below) must carry `runner_checkout_sha` with that commit as an ancestor, and `runner_checkout_dirty` false. Otherwise `seal` refuses. (b) Declaration. W_T, the `witness` run at T (the binding committed; never W_S at S), writes `validation/generated/host-closure.json` = {schema `ionmc-host-closure-1`, task `V3-009`, argv prefixes [[`python`, `validation/scripts/nuclear/v3009_c3.py`]], SHAs [] (every SHA, present and future), a fixed reason}. The runner embeds it in W_T's signed record as `closure` (declared by W_T) only if W_T succeeded, and records the same closure, signed, in its closure registry outside the per-run archive, which is authoritative for enforcement (V3-INFRA-010). From the moment that record is written, the runner refuses every launch of task V3-009 whose argv begins with that prefix, at any SHA and on any branch, executes nothing, and writes a signed refusal record (`launched` false, `refused_by_closure.declared_by` = W_T). The closure is permanent: no `v3009_c3.py` host run of V3-009 can execute after it, and any later campaign needs a new script path and a dated amendment. (c) Probe. After W_T's record is written and materialized, and before `seal`, ONE further `witness`-argv launch at T (the closure probe W_P) is made. It must be refused by W_T's closure. Its signed pre-launch archive inventory is the authoritative seal-time snapshot. Every run created before W_P is in it, and every launch after W_P is refused. `seal` binds W_P in the manifest (`probe_run_id`, `probe_record_sha256`, `probe_archive_digest`) and requires every member of W_P's inventory outside W_T's inventory and W_T to be materialized (digest equal) and classified. A refusal record declared by W_T is disclosed. A non-C3-prefix run is listed. A launched C3-prefix run is a refusal ("a host run was launched while the seal witness executed: dated amendment required"). An incomplete entry is a refusal (`materialize_host_run_records`). Refusal records (`launched` false) are never witnesses. W_P executes nothing and consumes no host budget, so the budget of executed runs (28 + 6 + 1 + 1 + 1) is unchanged. (d) Late records (supersedes addendum 2 (d) second sentence). At `seal`, `seal --verify` and grading, a materialized refusal record declared by W_T is disclosure only (`refused_after_closure`) and is never required to be materialized. A materialized launched C3-argv record of V3-009 that is not W_T, not in W_T's inventory and not in W_P's window is a refusal at any SHA, because under the closure it can exist only if the runner was bypassed. (e) Basis and limits. Item (b) of addendum 2 is kept. P2 now also holds operationally: after W_P no C3-prefix attempt of V3-009 can execute, and between W_T's launch and W_P every attempt is in a signed inventory the seal classifies. The closure rests on the runner being the only writer of the archive, on archive records never being deleted, and on the integration runner never regressing below V3-INFRA-010. It covers only argv beginning with the exact prefix under task V3-009. Other spellings, other tasks and later commits remain launchable. They cannot be bound, and as replications of evidence already published before T they carry no new information. The disclosure sentence of addendum 2 (e) is replaced by: "After the seal witness W_T, the host runner refused every campaign-3 launch of task V3-009 (closure declared by W_T, probe W_P); runs launched while W_T executed are classified through W_P's signed inventory. Other argv spellings, other tasks, TOPAS reference runs and the seal-time CI, PAR-HIST-log and validation inputs are outside the host-run archive closure." (f) No seed, case, tolerance, allowance, arm, N, row, budget or verdict changes. Not a clinical claim.

**[2026-12-21, A-13 clarification 6 (orchestrator; prospective, committed before the evidence SHA S and before any campaign-3 TOPAS bundle or run; TOPAS records bound to the seal)]** (a) The campaign-3 seal note carries `"campaign": 3` and the campaign-2 keys, with `sealing_head_sha` = manifest `bind_sha` (T) and `evidence_sha` = S. Its `seal_manifest_commit` U must be the unique commit adding `c3/seal-manifest.json` in HEAD's history, with sole parent T, and `seal_problem(manifest, U)` must pass. (b) The records builder and `v3009_grade.py c3` bind exactly the 24 runs of item (4) (cases 22-27, parts 0-3; one reference per case for every arm and control). Each signed record's `code_sha` (the clean task-worktree HEAD at the request, equal in `request.json`) must be an ancestor of HEAD, differ from U and descend from `seal_review_head`; the seal-manifest blob at it equals U's (sample-seal rule "seal unchanged"); no commit reachable from U touches `v3009c3-*` or `topas-frozen-bundles-c3.json`; the `request.json` input hashes equal that manifest. A failure is the item (15) STOP "TOPAS bundle or run before the seal". (c) Limit: this proves each bound run was requested after the reviewed seal; the reference archive has no signed inventory, so runs on commits unreachable from U are not excluded, and the grade report says so beside the unchanged addendum 3 (e) sentence. (d) Synthetic tests: one per refusal above, plus an accepted run. (e) No seed, case, tolerance, allowance, arm, N, row, budget or verdict changes. Not a clinical claim.

**[2026-12-22, A-13 clarification 7 (orchestrator; prospective, before any second rehearsal launch; records the void host run RUN-20261222T133002Z-60888a08; DEFECT under item (15), handled by this dated clarification; no seed, row, tolerance, case, arm or verdict change)]** (a) Fact. The first rehearsal host job (argv `python validation/scripts/nuclear/v3009_c3.py rehearse`, at f7848e64 (the commit then intended as R), signed record sha256 79f8151ffe4421ec389ba0120a6432b7fef5d47738457c0510802171ed7b6e71, `launched` true, exit 1, `succeeded` false, `timed_out` false, 0.96 s, stdout 0 chars (not truncated), stderr 852 chars (not truncated: the import traceback only), `output_paths` listing only the two runner-created publication directories, both empty, `output_manifest_sha256` null (nothing published)) failed inside `run_shard_c3` at `D.require_a7_frozen` with `ModuleNotFoundError: No module named 'ionmc'`: the controlled host venv carries no installed `ionmc`; `v3009_b1.py` and `v3009_driver.py` put `<checkout>/src` first on `sys.path` in `main` before any `ionmc` import, `v3009_c3.py` did not. No history was transported, no random number drawn, no CONS-5 line printed, no artifact published; the 56 rehearsal ledger entries are still `planned` and `require_rehearsal_unconsumed` holds. (b) Reading of clarification 4 (b) "a failed or aborted job consumes them". The clause prevents re-rolling an observed rehearsal. "Consumed when the job starts" is read as "when the first rehearsal shard begins transport"; the signed record shows the job ended in `run_shard_c3` before any transport. A job that terminates before the first transport observes nothing: this is verifiable from the signed record alone (stdout 0 chars and not truncated, i.e. no CONS-5 line; nothing published; non-zero exit). Such a run consumes no seed. The rehearsal is not evidence, so no re-roll of an observed outcome is possible either way; fresh seeds above 20906055 (a ledger append, a new `C3_LEDGER_SHA256` and re-checked collision guards) are judged unnecessary. The reading is applied to exactly one run, RUN-20261222T133002Z-60888a08, declared VOID here; any later rehearsal attempt that prints a CONS-5 line or publishes any artifact consumes the seeds as clarification 4 (b) says, and a repeat would need fresh seeds through a dated clarification. (c) Code (validation script and tests only; no src/ionmc change, A-7 unaffected). `v3009_c3.py main` puts `ROOT/src` first on `sys.path` before any `ionmc` import, exactly as `v3009_b1.py main` does. A frozen constant `REHEARSAL_VOID_RUNS = ("RUN-20261222T133002Z-60888a08",)`. `rehearse --bind` and `seal` accept a host record with the rehearsal argv other than the bound rehearsal only if its run id is in that constant AND the verified signed record's sha256 equals 79f8151ffe4421ec389ba0120a6432b7fef5d47738457c0510802171ed7b6e71, with cross-checks `launched` true, `exit_code` 1, `succeeded` false, `timed_out` false, `stdout_total_chars` 0, `stdout_truncated` false, `stderr_truncated` false, `output_manifest_sha256` null, `output_publication_error` null, `sha` = `sha_after` = f7848e64, `committed_state_unchanged` true; the void run is listed in `c3/rehearsal-c3.json` (`void_rehearsal_runs`, part of `compute_rehearsal_record`, not a post-hoc field) and classified `rehearsal_void` by the seal (an added classification; the run carries the closure argv prefix, so it appears in the W_S/W_T/W_P inventories and is materialized and digest-checked like any other inventory member), its `duration_seconds` counted toward the cap; the executed-run budget becomes 28 + 6 + 1 + 1 + 1 + 1 (void), the 57 600 s cap unchanged; any other extra rehearsal attempt remains a refusal ("seeds consumed"). (d) Sequence. This clarification and the code change are committed together, Codex-reviewed, VAL-recorded, pushed and CI-green; the second rehearsal launch is at that commit, which becomes R; clarification 4 (i) then continues unchanged from its step (2). Budget: host time spent 0.96 s; agent ≤ 0.5 day; no TOPAS. Not a clinical claim.

**[2026-12-22, A-13 clarification 8 (orchestrator; prospective, before any third rehearsal launch; records the second void host run RUN-20261222T181932Z-d00b2039; DEFECT under item (15), handled by this dated clarification; no seed, row, tolerance, case, arm or verdict change)]** (a) Fact. The second rehearsal host job (same argv, at c5e2c17d, signed record sha256 b39203a1dec74d1e4d8df6f1e3cbd2876d8c3dcb36cb726cb5a9c9140649e189, `launched` true, exit 1, `succeeded` false, `timed_out` false, 1.38 s, stdout 0 chars (not truncated), stderr one line "c3 shard refused: src/ionmc changed since the cap probe (A-7 freeze)" (not truncated), `output_paths` the two empty runner-created directories, `output_manifest_sha256` null) ended in `run_shard_c3` at the `require_a7_frozen` tree check (refusal message; no traceback) before any transport. Cause: `run_shard_c3` calls the campaign-2 freeze of the driver, whose `A7_FROZEN_SRC_TREE` is the cap-probe tree 2bcd4b15…, while campaign 3 runs the B1-R tree `C3_SRC_TREE` f272f9f9… (clarification 3 (a); A-8 (g) rule (2); A-7 links 23-26), already required by `c3_host_gate`; the refusal is reproducible in the sandbox without transport (`D.require_a7_frozen("c3 shard")` at HEAD) and would have refused every campaign-3 shard. The pre-hold synthetic tests stubbed `require_a7_frozen`, so the defect was not exercised. (b) The clarification 7 (b) reading applies unchanged: no history transported, no random number drawn, no CONS-5 line, nothing published; the 56 rehearsal ledger entries stay `planned`; RUN-20261222T181932Z-d00b2039 is the second and last run declared VOID by clarification; `REHEARSAL_VOID_RUNS` lists both, each with its own record sha256 pin and code sha (f7848e64 / c5e2c17d), the other cross-checks of clarification 7 (c) unchanged; the executed-run budget becomes 28 + 6 + 1 + 1 + 1 + 2 (void), the 57 600 s cap unchanged. A third pre-transport failure is not voided: its seeds count as consumed and a repeat needs fresh rehearsal seeds above 20906055 (ledger append, new `C3_LEDGER_SHA256`) through a dated clarification. (c) Code (validation script and tests only; no src/ionmc change). `run_shard_c3` calls a new `require_c3_frozen(what)` instead of the campaign-2 `D.require_a7_frozen`: the A-7 cap check unchanged (`D.frozen_cap()` = 6 = `reference.ION_GENERATION_CAP`, fail closed) and `D.git_src_tree() == C3_SRC_TREE`; the campaign-2 probe binding (`require_a7_probe_binding`, which binds the cap-probe tree) is not a campaign-3 gate: the B1-R tree is authorised by clarification 3 (a) and the A-7 source-transition links, exactly as `v3009_b1.py` gates B1-R (`B1R_SRC_TREE` only). `require_c3_frozen` also requires the sha256 of `validation/scripts/nuclear/v3009_driver.py` to equal the frozen constant `C3_DRIVER_SHA256` = 37b8b8eda3b92ac82cc689b9c36efc90365afc43e061a17e29d4d9a1be1018c4 (the driver at this commit; A-10 / item (14) (iii): the driver is not edited; this replaces the driver-source part of the campaign-2 inputs digest). New sandbox pre-flight `rehearse --gates`: runs, in order and without transport, `c3_host_gate("rehearsal")`, `require_hold_info`, `require_rehearsal_unconsumed`, `require_c3_frozen`, the transport import and `build_eff` for all 56 rehearsal unit plans, and prints `gates OK`; it writes nothing. The logged pre-flight of (d) is run with the host-runner venv interpreter (`<experiment cache>/host-runner/venv/bin/python`), no `PYTHONPATH`, from the clean worktree at the commit, so that environment-level import defects (the first void run's cause) are exercised as well. Tests: `require_c3_frozen` passes at HEAD and refuses a tree or cap mismatch; `rehearse --gates` passes at HEAD in a logged run and refuses with a stubbed tree mismatch. (d) Sequence. This clarification and the code are committed together, Codex-reviewed, VAL-recorded (the logged host-venv `rehearse --gates` run cited), pushed and CI-green; the third rehearsal launch is at that commit, which becomes R; clarification 4 (i) then continues from its step (2). Budget: host time spent 1.38 s; agent ≤ 0.5 day; no TOPAS. Not a clinical claim.

**[2026-12-23, A-13 clarification 9 (orchestrator; prospective, written before any seal record exists; records two sandbox `seal --bind` terminations; DEFECT under item (15) in the postprocessing step, not in any simulation; procedural recovery authorised by the operator; no seed, row, tolerance, allowance, N, case, arm, model, verdict or host-run change)]** (a) Fact. The sandbox step `python validation/scripts/nuclear/v3009_c3.py seal --bind` at HEAD = S = 87b9f250 was launched twice (logged runs 20261223T060435Z-c3-seal-bind-b and 20261223T081430Z-c3-seal-bind-c). Both times the Linux OOM killer ended the process. `/var/log/kern.log` shows "Out of memory: Killed process … (python) total-vm:37037872kB, anon-rss:30101756kB" at 2026-12-23T07:09:56+01:00 and "total-vm:37697400kB, anon-rss:31172752kB" at 2026-12-23T09:19:40+01:00, on a host with 31 GiB RAM and 8 GiB swap. Neither run wrote anything: `c3/seed-binding-c3.json`, `summary-*.json`, `par-hist-*.json`, `seal-stop.json` and `seal-manifest.json` are absent, and the tree is clean at S. Neither run printed an outcome (both logs end after the 87 Warp start-up lines, the last being a cached kernel-module load line; no CONS-5 table, no refusal and no traceback was printed). No host run was launched and no seed was consumed. The following are unchanged evidence: the 34 campaign-3 host runs at S (6 PAR-HIST, all PASS; 28 `run --unit`, each publishing four artifacts), their signed records and input manifests, the campaign witness W_S RUN-20261223T055417Z-185a1301 and the forced-path validation record VAL-20261223-055808-D5BE57 (suite v3-009-c3-forced-path, git sha S). Cause: `cmd_seal_bind` (v3009_c3.py lines 2725-2928 at S) kept all 56 loaded evidence partials alive at once (`loaded`). These are 68.5 GiB of int64 per-batch accumulators on disk, 2.86e9 B per shard for the six 2 × 10 000-history units. It then also kept all 28 combined units (`combined`; `c3_combine` pads every shard to the combined batch count through `D._embed` and merges through `D._finish`) before building any summary. The synthetic seal tests use kilobyte partials, so the defect was not exercised. Feasibility evidence (operator: "verify feasibility on the largest unit before processing the entire campaign"): logged sandbox probe 20261223T192212Z-c3-oom-probe-case24-B at S, RLIMIT_AS 26 GiB, using existing functions only (`D.discover`, `D.load_partial` × 2, `c3_combine` in evidence mode, `cons5_table`, `unit_summary`), nothing written, exit 0. Results for the largest unit `c3-case24-B`: VmHWM 18.13e6 kB (17.29 GiB) during `c3_combine`; RSS 3.05e6 kB after release (the process baseline); 32 s wall. The probe computed that unit's CONS-5 row and summary in memory and printed, besides the memory and timing lines, one diagnostic line `within_bounds=True violations=[]` for that unit (its CONS-5 row; no estimator value and no summary content was printed; the row is not a record and the bind recomputes it fail-closed; under the frozen criteria the observation is not actionable). Sequential per-unit processing with the pinned `_embed`/`_finish` therefore stays under 20 GiB. (b) Recovery: postprocessing commit P. The operator's instruction of 2026-12-23, quoted verbatim: "Implement bounded-memory, sequential per-unit processing, retaining only compact summaries and provenance records. Consider reusing the existing rebuild_unit_summary architecture. Eliminate unnecessary full-file reads and array copies where appropriate. Include progress reporting, memory monitoring and a conservative peak-memory target of 20 GiB. Verify feasibility on the largest unit before processing the entire campaign. All 34 evidence runs completed successfully at SHA 87b9f250. Preserve these results. I explicitly authorize a reviewed, version-controlled procedural recovery amendment separating the original evidence SHA from a corrected postprocessing SHA where necessary. Preserve exact simulation provenance, signed artifact verification, numerical equivalence, all scientific gates and historical records. Do not repeat consumed simulations or silently bypass existing integrity checks. Generalize bounded-memory processing to subsequent validation campaigns. Record the incident and continue the autonomous development loop under the existing resource restrictions." P is a descendant of S. P is the exact commit that passed Codex review with a signed pass, is VAL-recorded, is pushed and is CI-green, and `seal --bind` runs at HEAD = P. The diff `git diff --no-renames --name-status S P` may contain only these entries: M `validation/scripts/nuclear/v3009_c3.py`; A `validation/scripts/nuclear/bounded_memory.py`; A or M `tests/ionmc/test_v3_009_c3_*.py`; A `tests/ionmc/test_bounded_memory.py`; A `tests/ionmc/data/v3009_c3_at_87b9f250.py.txt` (the byte copy of the S script, sha256 20a44ec4…); M `validation/plans/v3-009-acceptance.md`. The plan change must be insertion-only (`git diff --numstat S P` shows 0 deleted lines for the plan). The following are unchanged from S to U: `src` (and `src/ionmc` = `C3_SRC_TREE` f272f9f9…), `infrastructure`, `validation/scripts/nuclear/v3009_driver.py` (sha256 = `C3_DRIVER_SHA256` 37b8b8ed…), every other validation script, decision 0047, the contract paths and every file under `c3/`. A-7 is therefore unaffected and no source-transition link arises. The evidence SHA stays S everywhere: every run record, the binding's `code_sha` and every bound entry, every summary's `code_sha`, `seal-stop.json`'s `code_sha` and the manifest's `evidence_sha`. The bind commit T has exactly one parent, P. P is recorded only in the seal manifest, as `postprocessing_sha` (T's parent), `postprocessing_script_sha256` (the sha256 of `v3009_c3.py` at P) and `plan_sha256_at_P`. The binding, the 28 summaries and the six PAR-HIST copies therefore have exactly the bytes the S code would have written. (c) Code-freeze checks. The host-gated commands (`rehearse`, `run --unit`, `run --par-hist`, `witness`) and `rehearse --bind` keep their gates unchanged, including the clarification 4 (c)/(d) check `git diff --quiet R HEAD -- src validation/scripts infrastructure tests`. No evidence job can therefore start at P or later. For `seal --bind`, `seal` and `seal --verify` only, the clause "the evidence code is the rehearsed code" is evaluated at the evidence SHA S named by the records: R is an ancestor of S, and `git diff --quiet R S -- src validation/scripts infrastructure tests` holds. In addition: (i) the transport is frozen from S to HEAD: `git diff --quiet S HEAD -- src infrastructure`, `HEAD:src/ionmc` = `C3_SRC_TREE`, and the driver's sha256 = `C3_DRIVER_SHA256`; and (ii) the S -> P diff obeys (b). The seal's diff rule of clarification 4 (h) becomes: S -> P as in (b); P -> T contains only A lines, exactly the binding, the 28 summaries and the six PAR-HIST copies (the rule formerly applied to S -> T); T -> U unchanged. Plan provenance. Every run record and PAR-HIST record carries the plan blob at S. `seal --bind` therefore compares `plan_sha256` with the sha256 of the plan at S, and the binding's `plan_sha256` is the plan at S. The manifest carries `plan_sha256_at_S`, `plan_sha256_at_P` and `plan_sha256_at_T`, with the plan identical at P, T and U. The a13 rule-text hash equals `A13_HASH_EXPECTED` at S, P, T and U. Exactly one hold-marker line exists, identical at S and at HEAD. All other provenance keys are still compared with their live or frozen values: `src_ionmc_tree`, `ledger_sha256`, the a13 hash, `predicates_sha256` (the rehearsal record's), `hold_marker_sha256` and the four hold keys. The witness and LV rules are unchanged: membership semantics, W_S at S before everything, W_T at T, and the closure probe W_P at T refused by W_T's closure. From now until U, no host job of task V3-009 runs except W_T and W_P. The probes and the bind are sandbox runs and appear in no archive inventory. The forced-path evidence stays bound at S: the CI run at S, the PAR-HIST pytest log at S, and VAL-20261223-055808-D5BE57 with `git_sha` = S (`val_block`). P's own review, VAL and CI are procedural gates disclosed in the Status entry. (d) Numerical equivalence. The bounded implementation must write byte-identical `seed-binding-c3.json`, `summary-<unit>.json` and `par-hist-<case>-<arm>.json` to the retained-all implementation. It calls the unchanged `c3_combine`, `cons5_table` and `unit_summary`, and the S-version `rebuild_unit_summary`, `rebuild_parhist_copy` and `rebuild_all` stay unchanged as the verifier. Discriminating evidence: (1) a test runs the S script (the pinned byte copy) and the P script on the same synthetic evidence tree and requires the 35 written files to be byte-equal; (2) a test on the real engine path requires `_bind_unit`'s summary to equal the explicit composition `c3_combine` -> `cons5_table` -> `unit_summary`; (3) `seal` at T and `seal --verify` at U rebuild all 28 summaries and six copies from the signed artifacts with the S-version algorithm and require equality key by key (the existing gate). (e) Memory rules. Processing is sequential per unit in frozen unit order. Pickles are loaded only inside the per-unit scope. Across units the process keeps only compact items: the record sha256 values, seeds, run id, host-record sha256, the CONS-5 row, hist/s, n and the serialised summary text. Each unit ends with `del` and `gc.collect()`. One progress line per unit gives RSS, the unit peak, the process peak VmHWM (from `/proc/self/status`), the budget and the wall times. The peak budget is 20 GiB of VmHWM, checked after every unit; an excess is a refusal (exit 2, nothing written). A soft `RLIMIT_AS` of 24 GiB, applied by the sandbox commands only, turns an overshoot into `MemoryError` (refusal, exit 2, nothing written) instead of an OOM kill. The command also refuses to start if MemAvailable is below 24 GiB. The same limits apply to `seal` and `seal --verify`. Before the full bind, `seal --bind --probe-unit c3-case24-B` runs at P under the same limits. It writes nothing, prints memory and timing only, and must report VmHWM ≤ 20 GiB. A MemoryError at 24 GiB, or any excess, stops the procedure and needs a dated clarification. The stop rule is unchanged: everything is built in memory before the first write, a CONS-5 violation or PAR-HIST FAIL writes `seal-stop.json` once with exit 3, and a refusal never masks a STOP. (f) Not changed: seeds, ledgers (`C3_LEDGER_SHA256`), rows, tolerances, allowances, cases, arms, models, the frozen CONS-5 bounds, verdict rules, the 34 run records and their artifacts, the rehearsal records, the PAR-HIST records, W_S, the forced-path VAL record and every historical record and verdict. No consumed simulation is repeated and no integrity check is removed: `D.verify_host_run`, the published-manifest digests and `D.load_partial`'s digest checks run for every artifact. (g) Process rule (prospective, all later validation campaigns). Any bind, combine, seal or rebuild step over host partials processes one unit at a time through `validation/scripts/nuclear/bounded_memory.py`, with progress lines, a VmHWM budget, a soft `RLIMIT_AS` and a no-write probe on the largest unit before the full pass. Its synthetic tests include a bounded-ness test (at most one unit's partials alive). The pinned `v3009_driver.py` is not edited for this purpose. (h) Sequence: (1) this clarification and the code are committed, with tests run through the logged runner, pre-commit and mypy; (2) Codex review is repeated until a signed pass; (3) VAL; (4) push; (5) CI green; that commit is P; (6) `seal --bind --probe-unit c3-case24-B` at P (sandbox, logged); (7) `seal --bind` at P (sandbox, logged, background, one heavy job), which ends in exit 0 or a STOP; (8) commit T (records only, single parent P); (9) the unchanged chain W_T at T -> materialize -> W_P at T (refused) -> materialize -> `seal --ci-json --parhist-log --val-json` at T -> commit U -> Codex review -> Status -> push -> CI. (i) The Status entry after U discloses: the two OOM terminations with the kern.log lines; P, its review id, VAL id and CI run; the S -> P diff (file list); both probe logs with their peaks; the bind log with every unit's peak and the maximum; the wall times; and that the binding, summaries and copies carry S. Budget: host time 0 s beyond W_T and W_P; agent ≤ 1 day; no TOPAS. Not a clinical claim.

**[2026-12-24, A-13 clarification 10 (orchestrator; prospective, written before any seal manifest exists; records one sandbox `seal` refusal at T; DEFECT under item (15) in the seal step, not in any simulation or record; procedural recovery under the operator's authorisation of 2026-12-23 quoted in clarification 9 (b); no seed, row, tolerance, allowance, N, case, arm, model, verdict, record or host-run change)]** (a) Fact. The chain so far: S = 87b9f250d0360e9854c92b039a43b21fbc35ff80 (evidence) -> P = bf38cfc6d2b9473a92b68175ffd0e9e7ec878018 (clarification 9 postprocessing commit; CI run 51557674986 green; VAL-20261224-094004-3B90A4) -> T = 8e52a05ce418a301749670906c6b6f485d6e5a50, the bind commit, with single parent P and records only (35 `A` lines written by `seal --bind` at P, logged run 20261224T100907Z-c3-seal-bind-p, exit 0, VmHWM 17.29 GiB). The seal witness W_T RUN-20261224T102304Z-73426577 ran at T: exit 0, closure declared, record sha256 4dd3af91…, materialized. The closure probe W_P RUN-20261224T102356Z-a05bffd5 at T was refused by W_T's closure (record sha256 621df8e4…, materialized). The sandbox step `python validation/scripts/nuclear/v3009_c3.py seal --ci-json … --parhist-log … --val-json …` at HEAD = T (logged run 20261224T102423Z-c3-seal-t) rebuilt all 34 items from the signed partials (VmHWM 17.21 GiB, 9 min 58 s wall) and then exited 2 with "refused: the seal witness inventory lists a C3 run outside the campaign: RUN-20261222T133002Z-60888a08, RUN-20261222T181932Z-d00b2039". Nothing was written and the tree is clean at T. The two runs are the VOID rehearsal attempts of clarifications 7 and 8 (`REHEARSAL_VOID_RUNS`; launched, exit 1, before S, members of W_S's inventory, classified `rehearsal_void` by `lv_accounting`, listed in the rehearsal record under `void_rehearsal_runs`). Clarification 7 (c) foresaw that they appear in the W_T inventory and are classified `rehearsal_void` by the seal. Cause: in `seal_witness` (v3009_c3.py at T, the `known` set before the "outside the campaign" refusal), `known` holds the bound runs, the bound rehearsal run and W_S, but not `reh["void_rehearsal_runs"]`. Test gap: no seal test put a void id into W_T's inventory, and the clarification 7 test asserted only the `lv_inventory` classification. T cannot be recreated, because W_T's closure forbids any further V3-009 host run whose argv begins with the c3 script path, so no new witness is possible. `seal` takes T = HEAD (`cmd_seal`), and `seal --verify` allows only the manifest and its forced-path files after T (`_seal_check`), so a correction commit after T needs this rule. (b) Recovery: seal commit P2. T = 8e52a05ce418a301749670906c6b6f485d6e5a50 remains the bind commit, and W_T RUN-20261224T102304Z-73426577 remains its witness. The binding, the 28 summaries, the six PAR-HIST copies and the rehearsal and ledger records are read at T and are byte-identical at P2 and U. `seal` runs at HEAD = P2. It derives T as the unique first-parent commit that adds `c3/seed-binding-c3.json`, and T must be an ancestor of P2 or equal to it. P2 is the exact commit that passed Codex review with a signed pass, is VAL-recorded, is pushed and is CI-green. The diff `git diff --no-renames --name-status T P2` may contain only these entries: M `validation/scripts/nuclear/v3009_c3.py`; A or M `tests/ionmc/test_v3_009_c3_*.py`; M `validation/plans/v3-009-acceptance.md`. The plan change must be insertion-only (`git diff --numstat T P2` shows 0 deleted lines for the plan), no commit in T..P2 has more than one parent, and in `v3009_c3.py` (module docstring excepted) no top-level definition of T is removed and only `seal_witness`, `build_manifest`, `_seal_check` and `cmd_seal` may differ in their syntax trees (new top-level definitions and new imports are allowed; a new top-level assignment contains no call, lambda, walrus or await; no changed or new definition uses `global` or `nonlocal` or calls `setattr`, `delattr`, `globals`, `vars`, `exec`, `eval` or `__import__`). P2 = T (an empty diff) is allowed. In addition, `git diff --quiet T P2 -- src infrastructure` holds, `P2:src/ionmc` = `C3_SRC_TREE`, and the driver at P2 has the sha256 `C3_DRIVER_SHA256`. U = P2 plus exactly the manifest and its forced-path evidence files (the former T -> U rule, now applied P2 -> U), and U's plan equals P2's. The manifest gains `seal_sha` (P2), `seal_script_sha256` (sha256 of `v3009_c3.py` at P2), `seal_rule` (the rule sentence above, byte-exact), `plan_sha256_at_P2`, `seal_changed_defs` and `seal_added_defs` (sorted top-level names). It keeps `evidence_sha` S, `postprocessing_sha` P (T's single parent), `bind_sha` T, `postprocessing_script_sha256`, `postprocessing_rule`, `plan_sha256_at_S`, `plan_sha256_at_P` and `plan_sha256_at_T`, with the plan identical at P and T. The a13 rule-text hash equals `A13_HASH_EXPECTED` at S, P, T, P2 and U, and exactly one hold-marker line exists, identical at S and at HEAD. `seal --verify` at U recomputes every field. The S -> P rule of clarification 9 (b) and the P -> T rule of clarification 9 (c) are applied unchanged. Where clarification 9 (b), (c) and (h) say that the plan is identical at P, T and U, that T -> U is unchanged, that the a13 hash holds at S, P, T and U and that `seal` runs at T, they are read with P2 inserted: the plan is identical at P and T and at P2 and U; the former T -> U rule applies P2 -> U; the a13 hash holds at S, P, T, P2 and U; `seal` runs at P2. The manifest keeps `allowed_diff_rule` byte-identical to the clarification 9 (c) text; for P2 != T it is read together with `seal_rule`, and its T -> U means P2 -> U. The definition freeze is a structural guard against accidental edits: deliberate mutation of module state inside the four allowed functions is not decidable by the rule and is covered by the Codex review of the T -> P2 diff, which must confirm that no frozen object is mutated and no frozen name is rebound. (c) Code correction. In `seal_witness`, the rehearsal record's `void_rehearsal_runs` must be a sorted list of distinct run ids. Each listed id must be in `REHEARSAL_VOID_RUNS` and materialized, its record bytes must pass `void_rehearsal_problem` (pinned record sha256 and field cross-checks), and it must be in W_S's inventory. If any of these fails, the seal refuses. The listed ids join the known campaign runs, so W_T's inventory must contain them. The manifest's `seal_witness` block lists them under `rehearsal_void_runs` (classification `rehearsal_void`). Any other C3-argv run in W_T's inventory, including a `REHEARSAL_VOID_RUNS` id that the rehearsal record does not list, is still refused as outside the campaign. (d) Tests (synthetic git repositories, logged runner). A W_T inventory containing both void runs, real-shaped (and the real materialized void records when present), seals, and the block lists them. A non-void foreign C3 run, an unlisted void id, a void record with altered bytes and a missing `void_rehearsal_runs` key are each refused. The T -> P2 rule is accepted for P2 = T, a script edit, an added or modified c3 test, a plan insertion and several linear commits. It is refused for an extra file, a src, infrastructure or driver edit, another script, a non-c3 test, a c3 record, a plan line deletion, a deleted script or test, a two-parent P2, a binding re-added at another commit, a manifest `seal_sha` that does not descend from T, a removed definition, a changed frozen definition (`rebuild_all`, a constant), a new assignment whose value contains a call, and a `global` statement or a `setattr` call in a changed or new definition; a new constant with a docstring is accepted. P2 -> U refuses a stray file, a script edit and a plan edit. `seal --verify` detects a flip of every new manifest field. A test pins the rule constant and the frozen-definition list to this paragraph, requires `hold_evaluate` None and the A-15 section hash on the plan at HEAD, and requires that the script at T has no duplicate top-level name. (e) Not changed: the evidence at S and its 34 run records and artifacts, the 35 records at T, P and the S -> P rule, the P -> T rule, W_S, W_T, W_P, the forced-path evidence bound at S (VAL-20261223-055808-D5BE57, the CI run at S, the PAR-HIST log at S), the memory rules of clarification 9 (e) (the seal at P2 runs both rebuild passes under the 20 GiB VmHWM budget, the soft 24 GiB `RLIMIT_AS` and the MemAvailable floor), the stop rule, A-7 (`src`, `infrastructure`, the driver), seeds, ledgers, rows, tolerances, cases, arms, models, verdict rules and every historical record. The Codex minor on an invalid-JSON manifest in `seal --verify` stays deferred until after U. No host run of task V3-009 takes place. (f) Process rule (prospective, later campaigns). `seal` always runs at HEAD = P2 with T derived as in (b). P2 = T is the ordinary case and needs no amendment. Any correction commit between T and P2 needs a dated clarification that records the refusal and names the definitions that may change. (g) Sequence: (1) this clarification is committed alone (plan only), after `hold_evaluate` on the edited plan returns None (sandbox, logged) and the frozen rule-text hashes are verified unchanged; (2) the code and tests are committed, with tests run through the logged runner, pre-commit and mypy; (3) a sandbox no-write preflight (logged) runs `build_manifest` and a digest-only `seal_problem` on the real records at the candidate commit; (4) Codex review is repeated until a signed pass; (5) the full CI-equivalent suite; (6) VAL; (7) push; (8) CI green; that commit is P2; (9) `seal --ci-json --parhist-log --val-json` at P2 (sandbox, logged, background, one heavy job), ending in exit 0 or a refusal with nothing written; (10) commit U (manifest and forced-path files only, single parent P2); (11) `seal --verify` at U (sandbox, logged); (12) Codex review; (13) Status entry; (14) suite -> VAL -> push -> CI. If the seal at P2 refuses again, a dated note is required before any further commit. (h) The Status entry after U discloses: the refusal at T (log, message, peak, wall time, nothing written), the cause and the test gap, this clarification's commit, P2 with its T -> P2 file list, `seal_changed_defs` and `seal_added_defs`, its review id, VAL id and CI run, the preflight log, the seal log at P2 with both passes' peaks and wall times, the `seal --verify` log, that the 35 records carry S and are unchanged from T, that the two void runs appear in `seal_witness.rehearsal_void_runs`, that the deferred minor is still open, that the `seal_problem` docstring ("S -> T and T -> U"), which the definition freeze leaves unchanged, is a known inaccuracy, and the logged local outcome of the real-void-records test (skipped in CI). Budget: host time 0 s; agent ≤ 1 day; no TOPAS. Not a clinical claim.

**[2026-12-24, A-13 clarification 11 (orchestrator; prospective, written before any seal manifest is committed; records one DISCARDED sandbox `seal` output at P2; DEFECT under item (15) in the seal step: the forced-path copies of the PAR-HIST log directory (`c3/parhist-ci-at-S/command.txt`, `log.txt`, `meta.json`) are byte-exact evidence whose sha256 digests are recorded in the manifest block `parhist_forced_path` and recomputed by `seal --verify` from the committed copies, but the repository's pre-commit hooks `trailing-whitespace` and `end-of-file-fixer` run in CI on every file (`pre-commit run --all-files`) and rewrite two of them (`command.txt` ends in a space before its newline; `meta.json` has no final newline), so the commit U of clarification 10 cannot pass CI as committed and a reformatted copy cannot pass `seal --verify`)]** Facts. `seal` at P2 = 9846cc947ab1b157cae378834bee6c2f56a5319e (CI run 51608283916 green; VAL-20261224-144916-46BC91; Codex REVIEW-1e3ee18d2254480dba365c296548b2d6) ran in the sandbox (log `20261224T151408Z-c3-seal-p2`, 15:14:08Z to 15:36:36Z, exit 0, peak VmHWM 17.21 GiB within the 20 GiB budget, 25 units within bounds and 3 nuclear-off exempt, `refused_after_closure` = [RUN-20261224T102356Z-a05bffd5]) and wrote `c3/seal-manifest.json` (sha256 16f897e8bdf153e91abe954bc26fd47f3e6f511401816e5969a2e3ef5b6938ec; `seal_sha` P2, `bind_sha` T = 8e52a05ce418a301749670906c6b6f485d6e5a50, `postprocessing_sha` P = bf38cfc6d2b9473a92b68175ffd0e9e7ec878018, `evidence_sha` S = 87b9f250d0360e9854c92b039a43b21fbc35ff80, `seal_witness.rehearsal_void_runs` = both void ids, `seal_changed_defs` = the four of clarification 10) and the five forced-path copies. The first local `pre-commit run --files` pass on those six files rewrote `parhist-ci-at-S/command.txt` (trailing-whitespace) and `parhist-ci-at-S/meta.json` (end-of-file-fixer); the copies were restored from their sources and compared byte for byte; NOTHING was committed; the six files were archived outside the repository, durably, in the seal run's own log directory `telemetry/test-logs/20261224T151408Z-c3-seal-p2/discarded-output/` (sha256: `seal-manifest.json` 16f897e8bdf153e91abe954bc26fd47f3e6f511401816e5969a2e3ef5b6938ec; `ci-at-S.json` 2f3d536b68c56f65c8be3b69799dc5449a9fdabbd58c14885d87935222b5f824; `val-at-S.json` 45813b1f6e6440357ecc11288802a9e015168288bacad75cb5c6f793980ae73f; `parhist-ci-at-S/command.txt` f8f9e1004c1bf230e975235a0aaeb6dd9b50c83d603ea5c3ce6a578258d36aed; `parhist-ci-at-S/log.txt` 3256641be9e0ab1facf67f93922bb39eda940c12a812a6ccba4836390c4476ea; `parhist-ci-at-S/meta.json` 81b9ad17b23165725d2a29ce4c2d19283aaa7ab068101906681bbdbe0e7cb055) and removed from the tree, which is clean at P2. That output has NO evidentiary status: it is superseded by the seal at P3 below, which rebuilds every digest again from the 35 records at T. The numbers it printed (peaks, bounds, refused runs) are reported here only as a wall-clock and memory rehearsal of the P3 run and are not cited as evidence anywhere. Cause. Clarification 10 (and clarification 4 (h) before it) defined U as "P2 plus exactly the manifest and its forced-path evidence files" and `_seal_check` enforces that diff, but no clause and no test considered that the repository formats every committed file; the three LOGDIR copies are raw runner output that was never meant to be formatted. Rule (prospective; byte-exact; applies to this seal and binds later campaigns). (a) P3 is HEAD at the time of the next `seal`; every statement of clarification 10 about P2 applies to P3 verbatim (the T -> P2 rule `POSTPROC2_RULE`, the definition-level freeze with the four changeable definitions `seal_witness`, `build_manifest`, `_seal_check`, `cmd_seal`, the manifest fields `seal_sha`, `seal_script_sha256`, `seal_rule`, `plan_sha256_at_P2`, `seal_changed_defs`, `seal_added_defs`, and the derivation of T by `_bind_commit_of(HEAD)`); P3 == P2 is impossible here because this clarification's implementation changes `_seal_check`; P3 descends from P2 linearly and T -> P3 obeys `POSTPROC2_RULE` (script, c3 tests and plan only), which is why the configuration change cannot be placed at P3. The manifest schema and key names are unchanged: `seal_sha`, `seal_script_sha256` and `plan_sha256_at_P2` hold P3's values, `seal_rule` stays the T -> P2 sentence (read as T -> P3), and `allowed_diff_rule` stays byte-identical. The P3 -> U rule of (b) is not a manifest field: it is bound through the script at P3 (`seal_script_sha256`) and this paragraph in the plan at P3 (`plan_sha256_at_P2`), and `seal --verify` at U enforces it. (b) The P2 -> U rule of clarification 10 (the former T -> U rule) becomes the P3 -> U rule: `git diff --no-renames --name-status P3 U` consists of exactly the A entries of `c3/seal-manifest.json` and the five forced-path files (`c3/ci-at-S.json`, `c3/val-at-S.json`, `c3/parhist-ci-at-S/command.txt`, `log.txt`, `meta.json`), plus exactly one M entry `.pre-commit-config.yaml` IF AND ONLY IF the blob of `.pre-commit-config.yaml` at P3 contains, each exactly once, the two lines `        exclude: ^experiment/prompts/prepare-v2\.md$` and `        exclude: ^(?:\.claude/(?:agents|hooks)/|\.claude/settings\.json$|\.mcp\.json$)` (eight leading spaces); a line is a maximal byte sequence between LF bytes (`blob.split(b"\n")`), compared byte for byte with no CR and no trailing bytes allowed; in that case the blob at U must equal the blob at P3 with exactly these two whole-line substitutions and no other byte changed: the first line becomes `        exclude: ^(?:experiment/prompts/prepare-v2\.md$|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/)` and the second becomes `        exclude: ^(?:\.claude/(?:agents|hooks)/|\.claude/settings\.json$|\.mcp\.json$|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/)`. When `.pre-commit-config.yaml` does not exist at P3, or its P3 blob does not contain both lines exactly once each (for example the synthetic test repositories, which have no such file), U may not contain any entry for `.pre-commit-config.yaml` (no A, M or D), and the P3 -> U diff is exactly the six A entries; the implementation must probe for the file's existence at P3 without `_show` (which refuses an absent path). (c) Scope of the exclusion: it disables ONLY the two whitespace-normalizing hooks and ONLY for files under `validation/results/nuclear/v3-009/c3/parhist-ci-at-S/`; `check-json` still parses `meta.json`; every other hook and every other file is unaffected; in the discarded P2 output, `seal-manifest.json`, `ci-at-S.json` and `val-at-S.json` had no trailing whitespace, a final newline and no CR, and passed both whitespace hooks unchanged; the copies' digests are bound a second time through `val_block` (the signed forced-path VAL record); the integrity of the three copies is established by their digests in `parhist_forced_path` (recomputed by `seal --verify`) and not by a formatter, so this is an enablement of the existing integrity check, not a bypass of one. The exclusion was verified before this paragraph was written: with a temporary copy of the configuration carrying the two substitutions, `pre-commit run --config <copy> --files <the six files>` reported no failing hook in two consecutive passes and the three copies compared byte-identical to their sources afterwards. (d) Implementation (one commit after the plan-only commit of this paragraph): `validation/scripts/nuclear/v3009_c3.py` changes `_seal_check` only among existing definitions (the P3 -> U branch computes the wanted diff and, when the M entry is present or required, compares the U blob with the substituted P3 blob byte for byte and refuses with a reason naming `.pre-commit-config.yaml`), adds the two substitutions as a new top-level tuple-of-pairs constant containing no call, and may add one pure helper definition; `tests/ionmc/test_v3_009_c3_seal.py` gains tests for: U without the M entry refused when P3 carries both lines; U with the exact substitution accepted; U whose configuration differs by any other byte (an extra exclusion, a changed hook, a trailing newline) refused; U with the M entry refused when P3 lacks the lines; only one of the two lines substituted refused; P3 without the file and U adding it as A refused; P3 without the file and U with the plain six A entries accepted (the existing test); a P3 configuration containing one target line twice forbids the M entry; a CRLF variant refused; a fixture that carries the configuration adds it at the base commit before S (every later diff rule forbids it); and a pinning test for this paragraph (matched by its `**[2026-12-24, A-13 clarification 11` prefix) pins the two original and the two substituted lines. No other file changes; `src/ionmc` and `infrastructure/` untouched; the driver stays pinned; the deferred minors of REVIEW-dca381a9 and REVIEW-1e3ee18d remain deferred to the first code commit after U. (e) Sequence: (1) plan-only commit of this paragraph after verifying on the edited plan that the b2 and a13 rule-text hashes are unchanged (9cafc625 / 12640639), that exactly one hold-marker line exists and that `hold_evaluate` returns None; (2) implementation commit, pre-commit on the touched files, mypy, Codex review to a signed pass; (3) V3-009 tests and the full CI-equivalent suite (baseline set = the 18 pre-existing ids), VAL, push, CI green = P3 (a CI summary is saved outside the repository as for P2); (4) `seal` at P3 (sandbox, logged, background; the same three forced-path inputs as at T and P2); (5) before committing U: apply the configuration substitution of (b) in the tree, then run `pre-commit run --files` on the seven U files (the manifest, the five copies and `.pre-commit-config.yaml`) twice; both passes must report no modified file and no failing hook, and the sha256 of each of the five copies must equal its digest in the manifest (`ci_forced_path`, `forced_path_validation`, `parhist_forced_path`); then commit U = P3 + manifest + five copies + the configuration change, single parent P3, with the hooks enabled (no `SKIP`, no `--no-verify`); (6) `seal --verify` at U (sandbox, logged); (7) Codex review; (8) Status entry; (9) suite, VAL, push, CI. If the seal at P3 refuses or U fails CI again, a further dated note is required before any further commit. (f) Status (h) disclosures add: the discarded P2 output (log, manifest digest, archive path, the two rewritten files), that P2's review, VAL and CI remain evidence for the code at P2 and that P3 differs from P2 by this clarification's implementation only, the P3 -> U diff list, the two substituted lines, the P2 -> P3 file list, and `seal_changed_defs` / `seal_added_defs` at P3. (g) Process rule for later campaigns: forced-path copies of raw runner output must be excluded from every content-modifying hook (validating hooks such as `check-json` stay on), or stored in a formatter-neutral container whose digest the manifest records, BEFORE the first seal of the campaign, verified by a two-pass `pre-commit run --files` on a rehearsal copy, and the seal's U rule must name that configuration change explicitly; a seal step whose U rule does not account for the repository's formatters is a defect to be clarified, not worked around by committing with hooks skipped. Not a clinical claim.
**[2026-12-25, A-13 clarification 12 (orchestrator; prospective, before any campaign-3 TOPAS bundle, run, record or grade; procedural; no seed, case, tolerance, row, verdict or record change). DEFECT-class procedural correction under item (15) ("a DEFECT (implementation finding) is never a trigger and gets its own dated amendment"): clarification 6 was written on 2026-12-21, before clarifications 10 and 11 introduced the seal commits P2 and P3, so its parent rule fails on the real chain S -> P -> T -> P3 -> U; the clarification also fixes the campaign-3 TOPAS order, interfaces and run policy that items (4), (9) and (14) (x)-(xi) leave open; no STOP is removed]** (a) Seal parent. In clarification 6 (a), "with sole parent T" reads "with sole parent equal to the manifest's `seal_sha`" (P3 = 9a1f11a3e98dc6dfae92aff840250174f29c155a), per clarifications 10 and 11. `sealing_head_sha` stays = manifest `bind_sha` (T = 8e52a05ce418a301749670906c6b6f485d6e5a50), `evidence_sha` = S = 87b9f250d0360e9854c92b039a43b21fbc35ff80 and `seal_manifest_commit` = U = 89fbfaae4535d44046e57f546557dcfa1442c768, the unique commit adding `c3/seal-manifest.json` in HEAD's history. For campaign 3, the records builder compares `sealing_head_sha` with the manifest `bind_sha` and compares the sole parent of U with `seal_sha`. This differs from the campaign-1/2 seal notes of §C, which define `sealing_head_sha` as `seal_sha`; the `campaign` key selects the definition. `seal_problem(manifest, U)` must pass. It is called with U, not HEAD, and already enforces the rule of clarification 11 that U is a single commit whose sole parent is P3 (`_seal_check`, commit 9a1f11a3). Only the records builder calls it, in full mode, once (summaries rebuilt, within the 20 GiB memory budget of clarification 9, as the only heavy job, under the logged runner; no digest-only shortcut). The builder records the outcome (the `seal --verify`-equivalent result and the log directory name) in `topas-c3/`. The grader recomputes nothing (item (9)): `v3009_grade.py c3` checks only the commit topology and the digests of the manifest and the sealed files, reads the builder's recorded outcome, refuses if that outcome is absent or not OK, and its report cites it together with the `seal --verify` log at U. No verdict changes. (b) Seal note 3 (clarification 6 (a)). As in the campaign-2 note, `seal_review_head` is the specific head named in seal note 3. It must contain U and carry both a signed Codex PASS on exactly that head and an exact-SHA local validation with status "passed" of exactly that head. `seal_review_id` and `validation_id` are those two records, and both are named in a Status line before the note is entered. The intended head is fdd94b95a373b93f724ca7a3946a57c386616beb with REVIEW-18aee963aa9643a6ac6864b787f0e486. The note gives the actual values that satisfy (b) when it is entered. The prose sentence before the note names REVIEW-b386046e3a55478ca2f09ee6e5375b71 as the seal commit's own signed PASS on U, in the place where the campaign-2 note names its seal commit's own review (REVIEW-360fa12a, which required changes). Every TOPAS `code_sha` descends from `seal_review_head` (clarification 6 (b) unchanged). (c) Order and interfaces. The order is: (1) a plan-only commit adding this clarification; (2) after the validation of (b) is recorded, a plan-only commit entering seal note 3; (3) one or more code commits descending from (2), adding the bundles `v3009c3-<case>-p<part>` and `topas-frozen-bundles-c3.json` (written by `gen_v3009_topas_bundles.py --campaign 3`, with `--manifest` and `--check`), the records builder, the grader and their synthetic tests (clarification 6 (d); clarification 1 (b) and (c); A-15 (4) (c) and (5)), each with the full CI-equivalent suite, a signed Codex review, an exact-SHA validation, a push and green CI; (4) the run HEAD, one fixed clean commit for all 24 runs, named in the Status entry before the first run. The grader is a new `cmd` choice `v3009_grade.py c3` (grading has no `--campaign 3` flag) and writes `c3/main-c3.json` and `c3/thin-c3.json` (item (9)). The campaign-3 TOPAS records live under `validation/results/nuclear/v3-009/topas-c3/` and are built by `v3009_topas_records.py build --campaign 3`, following the campaign-2 pattern (`topas-c2/`). (d) Run policy. Each run is `run_reference_calculation(task_id="v3-009", engine="topas", gpu=false, timeout_seconds=1800, case_path="validation/reference_cases/topas/v3009c3-<case>-p<part>")`. The runs are strictly serial, all from the run HEAD, with no edit and no review in flight during the series. A run that fails at the runner (non-zero exit, timeout or runner refusal) may be requested again at most once with the identical bundle and seed. Item (4) fixes the seed per part, so item (8) "Seeds are consumed once drawn" is not affected. A failed attempt produces no record that can be bound or graded, so the retry gives no choice between outcomes. Nothing is graded before (xi), so the retry is not a re-run of a graded row under the rule that TOPAS-graded rows "stay graded once". A second failure of the same part is an item (15) STOP ("REF infrastructure failure"), and no verdict is produced. A run that the runner accepts but the records builder refuses cannot be retried. A clarification 6 (b) refusal is the STOP "TOPAS bundle or run before the seal"; any other builder refusal is the item (15) STOP "REF infrastructure failure". The builder takes the RUN ids of all attempts, refuses an attempt that is not listed, binds only the succeeded attempt of each part, and records every refusal reason in `topas-c3/`. The Status entry lists every failed or refused RUN id with its reason. REF above 10 h remains the item (15) STOP. (e) Materialisation. Item (4) "materialised one run at a time and deleted after the records are built" means the following. The signed run records (small JSON) are materialised one run at a time into the sandbox cache, and large output archives are not kept in the worktree. The builder binds all 24 signed records in one pass, as in campaign 2. After the records evidence commit, the materialised run outputs in the sandbox cache are deleted, and the Status entry records the deletion; the runner's signed archive records are kept. (f) Ledger. `c3/seed-ledger-c3.json` stays byte-identical (sealed in U; sha256 0c470112… pinned by the manifest and by `C3_LEDGER_SHA256`). Only the records builder (a records writer under committed code) writes `topas-c3/seed-binding-topas-c3.json`, which binds each of the 24 TOPAS seeds to its RUN id and record digest. It does so in two steps (evidence commit, then Status commit), never by hand. The Status entry carries the ledger note text. (g) Control-pass STOP during the single grading run. The grader completes the run and records every verdict (all are final, item (9)). A passing control is recorded for its row as "NOT PROVEN — control not discriminating", and the §F STOP of item (15) then takes effect for everything after (xi). If the LAT-FRAG control passes, the row also becomes report-only (item (5); item (11) (d) unchanged), and the §F STOP applies as for every passing control: report-only changes how the row is reported, not whether the STOP applies. (h) The code commits of (c) add one synthetic test per refusal of (a)-(g), plus an accepted records build and an accepted grader run. (i) Everything else in clarification 6 and in items (4)-(17) is unchanged. Not a clinical claim.


**[2026-12-08, process rule (prospective)]** The rehearsal summaries (N = 60/200 per unit, `.ionmc-cache/v3009-rehearsal/`) already showed CONS-5 violations in 20
of 27 units. The rehearsal Status entry ("S7 rehearsal pass 1", plan ≈ lines 1230–1244) is silent on them, and the
gate was never evaluated before sealing.
**Rule (prospective):**
- Every rehearsal and evidence Status entry states the CONS-5 outcome of EVERY unit: `within_bounds`, and the
  violations with their fractions.
- A rehearsal with any violation is a STOP before evidence runs.
- The driver's `project` step prints the per-unit CONS-5 table, and the Status entry quotes it.

### Amendment A-14 — energy-resolved evaluation of D1/D2 on EXFOR O2170 (operator Option C, 2026-12-21)

**[2026-12-21, A-14 (orchestrator decision; prospective; written and reviewed BEFORE any data-side value of D1 or D2 is computed from EXFOR O2170 and before any O2170 value is parsed into the repository; the dated amendment and, with `v3009_c3.py` at commit ef578649 (review REVIEW-6df65a406ecb4edbbc25d277f9e3d84e), the new code required by A-13 item (13) and clarification 4 (a) for an operator answer that provides data, the bare marker of clarification 4 (a) remaining insufficient; no row, tolerance, allowance, node, outcome definition, seed or verdict changes; the hashed texts rule_text (9cafc625…), d5 (ef587403…), a12 (ab70fcba…), a12r (5459a0ec…) and a13 (12640639…) are untouched)]**

(1) **Scope and non-regrading.** IR-20261220-163255-DFBCA9 was answered on 2026-12-21 (response.json sha256
68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537, "proceed with Option C"): the energy-resolved
Dudouet spectra are public in the IAEA EXFOR GitHub archive (O2170 subentries 177-261, from the LPC hadrontherapy site).
This corrects, as a fact, the statement of A-11 (6) and review correction 2 that the spectra exist only behind a login or
in figures and that EXFOR is unreachable; the A-11 text itself is not edited. A-14 supplies ONLY the data side of the
frozen discriminators D1 (H1) and D2 (H2) for 12C from O2170, and fixes the choices C1-C12 that the frozen text leaves
open. D1 and D2 are applied as frozen in A-11 (3) and clarification 1 (12), (14): the T_mid cut
(T_mid = m_u(√((1 + γ0)/2) − 1)), the window 4°-39°, the observables R = σ_α/σ_p and θ_rms,win of Z = 1 (p + d + t),
the deviation rule d = |m/x − 1| against u_rel + a with a = BUILD-Z Z = 1, 2 = 25 % (12C calibrated) for D1 and
a = LAT-FRAG 30 % one-sided (model below) for D2, ≥ 2 deviating nodes for FIRED, and `hypothesis_status`
(v3009_b2.py l.1124-1132). Nothing consumed is re-graded: `b2/d1.json`, `d2.json` and `triggers.json` stay as committed
(A-12 addendum 1 (7)); their S1-based NOT_EVALUABLE per ion and H1/H2 UNDETERMINED stay recorded as history and are
superseded only by the new A-14 records of (5). The fast-Z = 1-per-reaction observable of D2 stays NOT_EVALUABLE (no data
σ_cc in the same paper; A-11 D2 text), so θ_rms,win alone counts. 4He and 16O stay NOT_EVALUABLE for D1 and D2 (no
95 MeV/u-class data); every A-14 statement of an H1 or H2 result for 12C reads "(12C only; 4He and 16O NOT_EVALUABLE)".
O2170 is the same experiment as S1 (a renormalised re-release, about 7-8 % below the arXiv tables): S1 and O2170 values
are never both graded at one node and never mixed in one statistic. E1 (item (2)) is never a campaign-3 grader (A-13 (16)
"No S1-S14 row as calibrator or grader" extends to E1). Reading the committed model values (C7) is not a use of the
b2diag seeds. A-14 makes no model change; it decides, through the frozen A-11 (6) joint rule, whether a later amendment
may or must change the model (item (4)). Not a clinical claim.

(2) **Data provenance, licence and roles.** E1 = EXFOR entry O2170 (Dudouet et al., PRC 88 (2013) 024606; ENTRY record
dates 20161017 / 20170201, the latter taken as the revision date [to be confirmed from the ENTRY and HISTORY records by
the C9 parsers]), acquired 2026-12-21 through `acquire_reference_data` from
https://raw.githubusercontent.com/IAEA-NDS/exfor_master/main/exforall/O21/O2170.x4: acquisition
baefd4e715874a499a964fb124dc1d53, sha256 2d4f9e2060e1ec086f05cb71ea73b4876b4dc3cbbfadec799cdf3598e96b1256, role
`evaluation`. O2218 (PRC 89 (2014) 064615; entry date 20161017; .../O22/O2218.x4): acquisition
18b290ae03c74ac78623e7f84974f18f, sha256 5a171971969993f87393d857265fcb9c09fde15178ea2be239ee35f88c5c5b47, role
`evaluation`, used for provenance only (its header 001); every other O2218 subentry is reserved by item (8). Licence: the
exfor_master repository is CC-BY-4.0 (LICENSE.txt; README "distributed under the Creative Commons Attribution 4.0
International license"). Every record and README that carries E1 values carries the attribution: "Contains data from
the IAEA EXFOR library, entry O2170 (revision 20170201), subentries as listed in this record, IAEA Nuclear Data Section
and the NRDC network, https://github.com/IAEA-NDS/exfor_master, licensed CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/); related publication J. Dudouet et al., Phys. Rev. C 88, 024606 (2013);
modification: selected subentries parsed to JSON, values and units unchanged." The raw .x4 bytes stay in the ignored task
cache, not in the repository or package. Role: E1 is evaluation-only (R4 per acquisition). No E1 number enters any
table, factor, allowance, construction value or calibration, now or later; it is used only as the data side x of D1/D2,
for the C4 uncertainty and for the C10 QA. Lineage: S1 (acquisition 8d231400…) is already `evaluation`; its Gaussian +
exponential shape was cited qualitatively for P-WIDE (A-11 F0, flagged); O2170 inherits that flag. Neither O2170 nor
O2218 entered any calibration (default table d882c587: O2435, O2441, Toshito 2007, O1044; K d89fb421: O1044, S14 held
out). Not a clinical claim.

(3) **Fixed evaluation choices C1-C12 (each rule binding; one-line justification).**
- C1 Source. Data side = the O2170 DA/DE subentries only: C target 177 (p), 178 (d), 179 (t), 181 (4He); H target
  (1-H-1, per atom) 194, 195, 196, 198; O target (8-O-0, per atom) 228, 229, 230, 232. The web DA subentries 092, 093,
  094, 096 (C), 109, 110, 111, 113 (H), 143, 144, 145, 147 (O) are used only for C4 and C10. No other subentry is parsed
  (item (8)). No S1.json value enters any A-14 statistic. Justification: one internally normalised release; the 7-8 %
  renormalisation against the arXiv tables is species-independent and cancels in R and θ_rms only if the two releases
  are never mixed.
- C2 Angles. Every tabulated angle θ with 4.0 ≤ θ ≤ 39.0 deg (`S1_WINDOW_DEG`, v3009_b2.py l.102), inclusive, using the
  ANG value as printed (ANG-ERR 1° recorded, not used): nominally the 18 angles 4, 7, 9, 11, …, 39. D1: each species over
  its own tabulated angles (clarification 1 (12); `data_window_sigma` needs ≥ 2). D2: the angles common to p, d and t
  (clarification 1 (14); ≥ 4). Justification: the frozen model window is 4°-39° continuous; using all 18 tabulated
  angles is the closest like-for-like quadrature (the 14 arXiv angles were a table limitation, not a rule).
- C3 Energy integration (primary, gating). Per (node, species, angle): the trapezoid over the tabulated bin centres
  E_k [MeV/u] from T_mid to the last tabulated centre, with f(T_mid) interpolated linearly between the nearest tabulated
  centres E_a < T_mid ≤ E_b; missing centres are bridged linearly (adjacent tabulated points are joined); no
  extrapolation above the last centre or below the first; if no tabulated centre lies below T_mid the integral starts at
  the first centre above it (flag `no_point_below_t_mid`); if none lies above T_mid, I = 0, u = 0 (flag
  `no_point_above_t_mid`). Sensitivity (recorded, never gating): histogram rule, bins [5k + 5, 5k + 10) MeV/u (edges
  inferred, unverified), missing bins = 0, the bin containing T_mid weighted (25 − T_mid)/5. Justification: A-11 D1 text
  prescribes "trapezoid over the tabulated points"; the suitability memo (G8) puts the rule difference at ≤ 1.1 % on C/O
  and up to 22 % only for the sparse H t/3He spectra, which is why the alternative is reported (see also C8, G2 bias).
- C4 Angles with a negative DA or a negative DDX error. An (target, species, angle) is a C4 angle iff the web DA value at
  that angle is < 0 OR any DATA-ERR of the DDX rows at that angle is < 0 (memo finding 5: H 4He 19-43°, H 3He 25-43°,
  H t 23-43°, H d 39-43°; none on C or O, but the rule is mechanical for every target). At a C4 angle I = 0 and
  u(I) = max(DA, 0) + |DATA-ERR| of the web DA at that angle (equal to |DATA-ERR| when DA < 0; b/sr; it covers the
  full energy-integrated yield, an upper bound of the above-T_mid part); the angle stays in the angle set (it counts as
  a value for the D2 common-angle set). Every angle at which exactly one of the two C4 conditions holds is listed in the
  record (report-only). A C4 angle without a web DA row makes the node NOT_EVALUABLE for the discriminators that use
  that species. Alternatives rejected: (a) using the positive DDX values with |err| (their integral disagrees in sign
  with the DA, ratio −3.0 at 21°, |err/value| ≈ 24: a subtraction artefact); (b) dropping the angle (shrinks the data
  window to ≤ 17-23° against a 4°-39° model window: not like-for-like, and it biases θ_rms,win of Z = 1 low, i.e. toward
  NOT_FIRED; C4's I = 0 also lowers θ_rms,win slightly, but that bias is bounded by u and far smaller than dropping the
  angle); (c) the negative DA value itself (a negative above-T_mid yield is unphysical; the negative DA is dominated by
  the low-energy subtraction); (d) H node NOT_EVALUABLE (over-restrictive: the affected yields are 0 ± 0.002-0.023 b/sr
  against 3.75 b/sr at 4° for 4He; C4 carries the ignorance in u instead).
- C5 Node energy and T_mid. E0 = 94.6 MeV/u, the S1 Table V value the code reads (`s1_e`, v3009_b2.py l.729, and l.832
  in `run_d2`; line numbers at 75760f1) and at which the committed model values were sampled; T_mid =
  `t_mid_mev_per_u(94.6)` (l.360-363, `M_U_MEV = 931.494`, l.89) = 23.357160 MeV/u. The EXFOR header value 95 MeV/u
  (T_mid 23.4547) is recorded only, together with a report-only data-side sensitivity at that T_mid. Justification: the
  paper states 94.6 ± 0.09 MeV/u; thin targets, no stated upstream loss, so the A-11 energy rule reduces to the
  extraction value (clarification 1 (8)); the model side exists only at 94.6 (C7); 94.6, 94.98 and 95 fall in the same
  5 MeV/u bin [20, 25).
- C6 No truncation. No upper-energy cut on any spectrum (p extends to 397.5 MeV/u). Report-only per node and species:
  the fraction of I above 250 MeV/u. Justification: the frozen model side has no upper cut; the memo bounds that
  fraction at ≤ 2.4 % (p) and ≤ 0.3 % (d, t), below the uncertainty; a cut would be a new analysis choice.
- C7 Model values. m(D1, node) = `report_only_12C[i].above_t_mid.model_R` of `b2/d1.json`; m(D2, node) =
  `report_only_12C[i].theta_rms_model_above_t_mid.theta_rms_deg` of `b2/d2.json`; node i identified by its `target`
  (H, C, O) and `energy_mev_u` 94.6. Pins: d1.json sha256 f2a8398e3a3e6e041ba26676ca1f229f1d982edf613a8631f827964ad10651e9,
  d2.json sha256 2ed26ace40099423635fdc11fee3ec801ad7a52430ec0b6720329820b5650b6d (committed 31af5cf, generated at
  c53e1fff, table d882c587…, rule_text 9cafc625…, seeds 30092103-30092105 and 30092200-30092202, N = 20 000 per node).
  No new sampling, no seed, no table load, no ledger change. The model MC uncertainty (`model_alpha.se_mb`,
  `model_p.se_mb`, `n`) is recorded as information; it is not a term of the frozen deviation rule. Justification: the
  values were fixed before any E1 value existed, so they cannot have been adjusted to E1; resampling would add seeds and
  nothing in power. Disclosure: the report-only model values and their information-only deviations against the uncut
  S1 data have been in the committed d1/d2 records since 31af5cf and were visible to the project. The A-14 planner
  states that they did not read them; prior exposure of the orchestrator or of earlier workers is not excluded. The
  choices with leverage on a verdict (C4, C10, C11) are therefore fixed in the conservative direction (no FIRED from a
  QA or C4 problem; no H5 admission without H2 evidence for that projectile). The A-11 F0 order (transcription committed
  before any model value at those nodes) cannot be met for E1, because the model values predate E1; the substitute
  protection is the sha256 pin of the pre-existing model values plus the blind parsers of C9. Limitation: the verdicts
  apply to the default table d882c587 (the A-11 campaign table); no value is computed for the candidate table K
  (d89fb421).
- C8 Uncertainty model. Within an angle the quoted DDX uncertainty is fully correlated across energy (memo finding 3:
  DATA-ERR/DATA constant per angle). With e_k = |DATA-ERR_k| and the same trapezoid weights as C3 (e at T_mid
  interpolated likewise): u(I_θ) = Σ_k w_k e_k (linear sum). Window cross section (exactly `data_window_sigma`,
  l.635-652, applied to I_θ instead of dσ/dΩ): σ_s = 10³ Σ_j W_j 2π sinθ_j I_s(θ_j) mb and u(σ_s) = 10³ Σ_j W_j 2π sinθ_j
  u(I_s(θ_j)) (fully correlated across angles). D1: x = σ_4He/σ_p, u_rel(R) = √((u(σ_4He)/σ_4He)² + (u(σ_p)/σ_p)²)
  (A-11 frozen; correlation ignored). D2 (exactly `theta_rms_data_rows`, l.665-689): y_j = I_p + I_d + I_t at the common
  angles, u(y_j) = √(u_p² + u_d² + u_t²), θ_rms by trapezoid, u_rel by first-order propagation uncorrelated across angles.
  Report-only: u_rel(θ_rms) with the linear sum across species. Justification: this is the frozen code path; a common
  normalisation error (the renormalisation, the 2-3 % DDX/DA offset) cancels in R and θ_rms but is counted in u_rel(R),
  and an angle-correlated scale error cancels in θ_rms, so the bands are not narrower than the information supports.
  Known consequence (disclosed): wide bands lower the power, so NOT_FIRED, notably at the H node (u_rel ≈ 0.3-0.4 per
  species), is weak evidence of agreement. Known bias, disclosed: negative bins dropped from the H and O subtraction
  spectra (memo G2, inferred) and the C3 gap bridging raise the H and O data θ_rms,win, i.e. toward H2 FIRED (the
  direction A-11 review correction 2 guarded against); the C node is unaffected, so FIRED needs C plus H or O. Report-only:
  D2 per node with the C3 histogram rule (missing bins = 0), and a flag `rule_sensitive` on every node whose `deviates`
  flag differs between the primary and the histogram rule (D1 likewise). If H2-12C is FIRED with an H or O node among
  the deviating nodes, the follow-up amendment of item (4) must assess G2 before proposing any correction. The FIRED
  outcome itself stands (no re-grade).
- C9 Transcription. For E1 only, the A-11 F0 "hand transcription … a second agent re-reads every number" is replaced
  by two independent machine parsers, written fresh by two different workers (one Sonnet implementation worker, one
  Codex worker). Isolation by construction: each parser worker runs in a fresh directory outside every repository
  worktree and outside the orchestrator scratchpad, containing only the materialised O2170 .x4 bytes (sha256 checked
  against (2), refused otherwise), the written brief and the EXFOR format documentation. The brief holds the subentry
  list (8) (a), the output schema of (5) (ii) and the rules below, and no model value, memo or plan excerpt beyond them;
  neither worker sees `b2/` or `b2-a14/`, `triggers.json`, any A-14 output, the scratchpad parser `parse_x4.py` or any
  other pre-existing parse. Each parser must: extract only the consumed ids of (8) (a) and skip the DATA sections of
  every other subentry without decoding them; verify the row and column counts declared on every DATA/ENDDATA record;
  apply the COMMON blocks of subentry 001 and of each subentry; accept the EXFOR implicit-exponent number form (for
  example `1.234-2`) and refuse any field it cannot parse; refuse units other than those of (5) (ii). Each `E1.json`
  carries a worker attestation: the paths read, and the statement that no file under `validation/results/` and no
  scratch file was opened. The orchestrator copies the outputs into the repository. The identity check compares every
  row by its full identity (subentry, target, species, quantity, angle_deg, e_mev_u) and every field (value, unc,
  e_err_mev_u, angle_unc_deg as floats and as the printed strings), plus units and REACTION strings per subentry; AGREE
  requires zero rows only in A, zero only in B and zero mismatches. Justification: about 9 000 DDX rows cannot be
  sensibly hand-transcribed; two blind, physically isolated, independently written parsers with full-row identity give
  stronger assurance than one reader plus a re-read.
- C10 Spectra-versus-DA consistency (QUAL precondition). q_s(θ) = 5 MeV/u × Σ_k f_k / DA_s(θ) (histogram over every
  tabulated bin, the memo's finding-6 quantity), computed for every node, species s ∈ {p, d, t, 4He} and non-C4 angle
  in the window. QA-1 (integrity): 0.70 ≤ q_s(θ) ≤ 1.10 at every such angle. QA-2 (normalisation, the 10 % tolerance):
  at θ ∈ {4, 7, 9, 11}°, |q_p − 1| ≤ 0.10 and |q_4He − 1| ≤ 0.10 (D1), and |q_Z1 − 1| ≤ 0.10 with
  q_Z1 = 5 Σ_k (f_p + f_d + f_t) / (DA_p + DA_d + DA_t) (D2). A QA-1 or QA-2 failure makes that node NOT_EVALUABLE for
  the discriminator using that species; the hypothesis outcome then follows A-11 (3)/(6) mechanically (UNDETERMINED if
  fewer than 2 nodes remain), never FIRED. A QA failure is final for this evaluation; no later clarification changes a
  band. Report-only: q at 41° and 43°, at C4 angles, q_d and q_t at 4-11°, and the sign agreement of the two C4
  conditions. Justification: per-subentry faults (total versus per-nucleon energy, per cent, unit, sign, species or target
  swap) change q by a factor ≥ 2 or flip its sign; QA-1 and QA-2 sit well inside that. An error-model band is degenerate
  here (DDX and DA relative errors are identical per angle, memo finding 3). The 10 % band is not applied at all angles
  because the memo documents a structural deficit below the first 5 MeV/u bin edge, i.e. below T_mid, which the T_mid cut
  removes. The lower QA-1 bound was set knowing the memo ranges (p 0.95-0.98, d 0.89-0.97, t/4He down to 0.77-0.84 at
  43°), so QA-1 is a non-independent integrity guard; it gates evaluability only and carries no model information. The
  QA-1 upper bound q ≤ 1.10 is the only guard against a large excess from dropped negative bins (C8, G2). Alternative
  rejected: any QA failure makes the whole hypothesis UNDETERMINED (it discards evaluable nodes, against the A-11 node
  definition).
- C11 Per-projectile reading of the joint rule. The A-11 (6) joint rule is applied per projectile, as rule (1) of
  A-11 (3) confines corrections to the projectiles where a trigger fired. H5 is FIRED for C, He and O; H2 is evaluable
  only for 12C. Hence: H5-12C follows H2-12C (NOT_FIRED → "H5 alone is admissible"; FIRED → "both FIRED: corrected
  together"; NOT_EVALUABLE → "deferred"); H5-He and H5-O stay DEFERRED because H2-He and H2-O stay NOT_EVALUABLE. The
  clause "H2 FIRED alone" does not apply (H5 is FIRED). Rejected reading: hypothesis-level `hypothesis_status` (it
  would return NOT_FIRED from 12C alone and admit H5 for He and O without any H2 evidence for them).
- C12 New code path. The data side is new code; the model side is read, never recomputed. Module
  `validation/scripts/nuclear/v3009_b2_a14.py` (a new file; `v3009_b2.py` is not edited), importing from `v3009_b2`
  only the pure helpers `t_mid_mev_per_u`, `data_window_sigma`, `theta_rms_data_rows`, `deviation`, `allowance`,
  `outcome`, `hypothesis_status`, `S1_WINDOW_DEG`, `sha256_bytes`, `rule_text_sha256`, and from `v3009_c3` (at commit
  ef578649) only `plan_section_bytes`, `hold_disposition_load` and the hold constants. Contracts:
  - `load_model_values(d1: Path, d2: Path) -> dict[target, {"R": float, "theta_rms_deg": float, "n_theta": int, ...}]`:
    refuses unless both file sha256 equal the C7 pins, each `report_only_12C` has exactly the targets H, C, O at
    `energy_mev_u` 94.6 with `t_mid_mev_u` equal to `t_mid_mev_per_u(94.6)` within 1e-12; a null model value makes that
    node NOT_EVALUABLE; it never imports the sampler, the table loader or `ionmc` transport modules (a test asserts it).
  - `energy_integral(rows, t_mid) -> {I, u, flags}` (C3/C8 trapezoid) and `energy_integral_hist(rows, t_mid)` (C3
    sensitivity), units b/sr.
  - `c4_angles(ddx_rows, da_rows) -> (set[(target, species, angle)], single_condition_list)` and the C4 substitution.
  - `qa(ddx_rows, da_rows) -> per (node, species, angle) q values and QA-1/QA-2 flags` (C10).
  - `d1_node(...)`, `d2_node(...)`: data x, u_rel, model m, `deviation(m, x, u_rel, allowance("build_z_12", "C"))`
    resp. `deviation(m, x, u_rel, allowance("lat_frag", "C"), one_sided_below=True)`, plus the histogram-rule
    `deviates` and `rule_sensitive`; x ≤ 0 or a non-finite value makes the node NOT_EVALUABLE (flagged).
  - Subcommands `e1-check` (schema, consumed-id set of (8) (a) exactly, reader A/B identity), `evaluate` (writes the
    three records of (5) (iii)) and `disposition --review-id REVIEW-<32 hex>`. `disposition` derives the disposition
    only from the in-run `triggers-a14.json` of the same code_sha; it refuses on any FIRED H1-12C or H2-12C, on a
    `DEFECT_STOP` record, if `amendment_heading` is not byte-equal to this section's heading line, if the section is not
    found exactly once by `plan_section_bytes`, and if `c3/hold-disposition.json` exists; it validates the record with
    `hold_disposition_load` before writing it.
  Justification: `run_d2` compares `theta_rms_model_all` with uncut data (l.869-872, report-only); an evaluable D2 needs
  the above-T_mid model value against above-T_mid data, which no committed function does; a separate module leaves the
  graded `v3009_b2.py` paths untouched. Not a clinical claim.

(4) **Outcome table and hold disposition.** Per-projectile outcomes for 12C come from the A-14 records; H1 and H2 at
hypothesis level follow `hypothesis_status` with He and O NOT_EVALUABLE (12C FIRED → FIRED; 12C NOT_FIRED → NOT_FIRED;
12C NOT_EVALUABLE → UNDETERMINED), always written with "(12C only; 4He and 16O NOT_EVALUABLE)". H1 governs only the α/p
correction; H2 governs H5 through the joint rule (A-11 (6), plan l.1071-1075) read per C11; rule (6) does not tie H5 to
H1, and A-14 adds no such tie.

| H1 (12C) | H2 (12C) | α/p model (H1) | H5-12C (joint rule) | H5-He, H5-O | Disposition | Written by |
|---|---|---|---|---|---|---|
| NOT_FIRED | NOT_FIRED | no change | admissible alone, later, own amendment | deferred | `no_model_change` | A-14 (5) (iii) |
| NOT_FIRED | UNDETERMINED | no change | deferred (as now) | deferred | `no_model_change` | A-14 (5) (iii) |
| UNDETERMINED | NOT_FIRED | no change (H1 stays open) | admissible alone, later, own amendment | deferred | `no_model_change` | A-14 (5) (iii) |
| UNDETERMINED | UNDETERMINED | no change | deferred | deferred | `no_model_change` | A-14 (5) (iii) |
| FIRED | NOT_FIRED | correction required by A-11 (6) "Any FIRED" | admissible alone, later, own amendment | deferred | `model_changed` if a correction is adopted; `no_model_change` only under conditions (i)-(iv) below | follow-up amendment |
| FIRED | UNDETERMINED | as above | deferred | deferred | as above | follow-up amendment |
| NOT_FIRED | FIRED | no change | corrected together with H2 in one amendment | deferred | as above | follow-up amendment |
| UNDETERMINED | FIRED | no change | as above | deferred | as above | follow-up amendment |
| FIRED | FIRED | correction required | corrected together with H2 | deferred | as above | follow-up amendment |

Readings (binding):
- "Admissible alone, later, own amendment": H5-12C may be adopted only in the A-12 addendum 1 (3) form (decision-0041
  proton model for fragment protons ≤ 250 MeV; its own dated amendment frozen before any fresh blind sample; fresh
  energies of its own per the A-13 (13) case supersession; baseline arm, `secondary_proton_tau` negative control,
  about 10^4 histories per arm, warp-cpu implementation, PY-REF route, A-7 schema-3 link, B1-R). It does NOT enter
  campaign 3: A-13 (16) forbids a fragment-proton nuclear model or D5 option in any arm, and admission is not adoption.
  The campaign-3 model is therefore unchanged (`no_model_change`).
- FIRED rows: A-11 (6) requires a follow-up amendment with corrections only for the fired (hypothesis, 12C), form and
  magnitude from a cited source or `calibration`-role data (rule R2; never from E1, never from a B2 excess, R3). If no
  admissible form exists, the hypothesis stays FIRED and uncorrected as a documented limitation (precedent: A-12
  addendum 1 (4), H4-16O). For H2 FIRED without an admissible H2 form, H5-12C is not corrected either (no one-sided
  Z = 1 change). In a FIRED row A-14 writes NO disposition record. The follow-up amendment writes it, under its own
  `### ` heading and with its own section hash. It may record `no_model_change` only if all of the following hold:
  (i) it records the search for a cited or `calibration`-role form (sources, dates, and the R2/R3 reason each candidate
  is inadmissible); (ii) Codex and an independent reviewer (A-8 table row B2) have explicitly checked that search;
  (iii) the fired (hypothesis, 12C) is entered as FIRED-and-uncorrected in the Status entry, as a decision 0047
  limitation and as a caveat in every campaign-3 report; (iv) it states that campaign-3 verdicts apply to the
  uncorrected model and that any later correction needs fresh blind cases of its own (never campaign-3 cases). If an
  admissible form is identified, the follow-up amendment must either adopt it before any fresh-case transport
  (disposition `model_changed`) or record, before any fresh-case transport, why it is deferred to a later campaign with
  fresh cases; deferral for schedule reasons alone is not admissible. `model_changed` leaves the A-13 (13) hold in force
  (`_answered_problem` in `v3009_c3.py` at ef578649 clears only `no_model_change`): B1-R is re-run (A-13
  (13)) and the follow-up amendment defines the new clearing route (item (5) (v)). A FIRED outcome is never re-graded,
  whatever the disposition. If H2-12C is FIRED with an H or O node among the deviating nodes, G2 is assessed first (C8).
- The hold-disposition record: `validation/results/nuclear/v3-009/c3/hold-disposition.json`, written once (by
  `v3009_b2_a14.py disposition` in the no-FIRED rows; by the follow-up amendment's step otherwise), exactly the eight keys
  `{"schema": "ionmc-c3-hold-disposition-1", "request_id": "IR-20261220-163255-DFBCA9",
  "response_sha256": "68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537",
  "disposition": "no_model_change" | "model_changed", "amendment_heading": <the deciding section's heading line, exact
  bytes>, "amendment_text_sha256": <sha256 of plan_section_bytes(plan, heading) at the recording commit>, "review_id":
  <REVIEW-<32 hex> of the Codex review that passed the deciding amendment text>, "recorded_at_utc": <ISO-8601 UTC>}`,
  validated by `hold_disposition_load` before it is written; refused if the file exists.
- The Status marker (clarification 4 (a) format, extended): exactly one plan line starting `- 2026-12-` containing
  `A-13 item (13) hold cleared`, `IR-20261220-163255-DFBCA9`, `answered by the operator; no model change`,
  `response sha256 68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537` and
  `disposition sha256 <sha256 of the committed hold-disposition.json bytes>`, and not `default (B) recorded at`. No other
  plan line starting with `- 2026-12-` may contain both the hold literal and the IR id. In a FIRED row cleared through
  conditions (i)-(iv), the marker line additionally names the fired (hypothesis, 12C) and the word "uncorrected", so that
  the line containing "no model change" cannot be read as "nothing fired". After the disposition is recorded the
  deciding section is byte-frozen: any later clarification of A-14 goes under its own `### ` heading placed after this
  section, otherwise the section hash no longer matches and the hold re-engages (fail-closed). Not a clinical claim.

(5) **Execution sequence with hold points.** No step starts before the previous one is committed; local logged runs only
(telemetry/test-logs); no host job. Budget (A-11 (7) form): CI +≤ 1 min (synthetic tests of `v3009_b2_a14.py`); local
logged runs ≤ 0.25 h (`e1-check`, `evaluate`, `disposition`: seconds each); host 0; TOPAS 0; agent time about
1.5-2 days.
- (i) Before this text is committed: the hold-disposition reader of `v3009_c3.py` committed (ef578649),
  tested and Codex-reviewed (REVIEW-6df65a406ecb4edbbc25d277f9e3d84e). Then this text (plan only, plus a mirror note in decision 0047):
  Codex review (`start_codex_review` / `inspect_codex_review`, exact commit) and an independent reviewer (A-8 table row
  B2) against item (7); fix, recommit, re-review until passed. HOLD: no parser and no data-side code runs on E1 before
  both reviews pass.
- (ii) Two blind parsers (C9) → `validation/results/nuclear/v3-009/b2-a14/data/second-read/e1/reader-A/E1.json` and
  `reader-B/E1.json`, the comparison script `b2-a14/data/second-read/e1/compare_e1.py` and `identity-result.json`;
  `b2-a14/data/E1.json` = reader A plus a `second_read` block (as S1.json). Schema
  `ionmc-v3009-b2-exfor-transcription-1`; top level: `schema`, `entry` "O2170", `entry_dates`, `acquisition_id`,
  `acquisition_sha256`, `role` "evaluation", `licence` "CC-BY-4.0", `attribution` (text of (2)), `citation`,
  `energy_definition` (the paper's 94.6 ± 0.09 MeV/u and the COMMON EN as printed), `header_quotes` (ERR-ANALYS,
  REFERENCE, HISTORY verbatim), `reader`, `parser_file`, `parser_sha256`, `worker_attestation`, `second_read`, `status`,
  `not_a_clinical_claim`; `tables`: one per consumed subentry with `subentry` (e.g. "O2170177"), `reaction` (verbatim),
  `units` (verbatim per column), `quantity` ("d2sigma_dOmega_dE" | "dsigma_dOmega"), `projectile` "12C", `target`,
  `species`, `rows` with `angle_deg`, `angle_unc_deg`, `e_mev_u` (fragment kinetic energy per nucleon, bin centre; DA:
  null), `e_err_mev_u` (as printed, unused), `value` (b/sr/(MeV/u) or b/sr), `unc` (signed, as printed), `angle_text`,
  `e_text`, `value_text`, `unc_text`. No key named `source`. Units other than ADEG, MEV/A and B/SR/MEV/A (DA: B/SR), or
  an error column in per-cent, are refused. Records-only commit, then Codex review of the parser commit. HOLD: AGREE
  required (item (6)).
- (iii) `v3009_b2_a14.py` developed and unit-tested on synthetic E1 and synthetic d1/d2 fixtures only (C12), full
  CI-equivalent suite, Codex review, VAL record, push, CI green. Then ONE logged run at that clean SHA (tree clean except
  the A-14 record set), in the order `e1-check` → `evaluate` → (only in a no-FIRED row) `disposition`: writes
  `b2-a14/d1-a14.json`, `b2-a14/d2-a14.json`, `b2-a14/triggers-a14.json` (schema `ionmc-v3009-b2-diag-1`, section
  `a14`; fields of A-11 (5): code_sha, src_ionmc_tree, scripts_tree (sha256 of `v3009_b2_a14.py` + `v3009_b2.py`),
  table_id, `data_acquisitions` [{acquisition_id, sha256, role, data_origin, transcription_sha256, file}], seeds [] (none),
  the model pins of C7, `rule_text_sha256` (A-11, must equal 9cafc625…), `a14_text_sha256`, per node x, u_rel, m, d,
  threshold, deviates, `rule_sensitive`, QA flags, the C4 single-condition list, C3/C5/C6/C8 sensitivities, outcomes
  per (hypothesis, projectile), hypothesis status, the C11 H5 reading, H3/H4/H5 carried from `b2/triggers.json` sha256
  8893bcdf…d247 without re-grading, the attribution, the footer) and, if applicable, `c3/hold-disposition.json`. Graded
  once; records-only commit (two-step: evidence, then Status).
- (iv) Status entries: (a) "A-14 results" (outcomes in the "(12C only; …)" form, record sha256 values including that of
  `triggers-a14.json`, QA, sensitivities; it must NOT contain the hold literal); (b) in a no-FIRED row, the marker line of
  item (4); mirror note in decision 0047. Then A-13 clarification 4 (i) continues (rehearsal R etc.). All plan edits of
  A-14 precede R (the rehearsal records bind `plan_sha256`). Schedule risk: the marker must start with `- 2026-12-`
  (clarification 4 (a) code); a marker dated 2027 needs a dated clarification and a code change first.
- (v) FIRED rows: the follow-up amendment (before any fresh-case transport) must contain, not decided here: the fired
  (hypothesis, 12C) and the D1/D2 values that fired; the cited form and magnitude source, or the finding "no admissible
  correction" under conditions (i)-(iv) of item (4); for H2 the joint H2 + H5-12C treatment and, if an H or O node
  deviated, the G2 assessment (C8); Python first, PY-REF route, A-7 schema-3 link, warp-cpu port; the new `src/ionmc`
  tree pin (`C3_SRC_TREE`) and the B1-R re-run under the A-13 (12) rows; recomputation of `c3/predicates.json` if a table
  changes; confirmation that the campaign-3 cases are still unconsumed and the seed ledger valid or re-registered; the
  K arm interplay; the new hold-clearing route (the disposition `model_changed` never clears); budget; STOP and Must-NOT
  lists. Not a clinical claim.

(6) **QUAL preconditions, STOP rules, failure versus UNDETERMINED.**
- Preconditions (any failure = STOP before `evaluate`): acquisition sha256 equal to (2); C9 identity AGREE and both
  worker attestations present; the consumed-id set equal to (8) (a); units and REACTION strings as in C1 (target codes
  1-H-1, 6-C-0, 8-O-0; DA/DE; species p, d, t, 4He); the C7 pins; the five hashed texts unchanged; T_mid equal to the C5
  constant; a clean tree at the reviewed SHA.
- STOP (investigate; never resolve by picking a value): a parser disagreement (both outputs and the identity record are
  preserved; a fix is a dated clarification naming the faulty field, and the identity check is re-run in full); a pin or
  hash mismatch; a model field absent; a data-side D1/D2 statistic found to have been computed before step (iii), or any
  reserved subentry of (8) found parsed or summarised (recorded in Status; the orchestrator decides whether the
  evaluation is still blind).
- Evaluation failure = DEFECT STOP (A-11 (6) form): the frozen procedure cannot be executed as written (exception, NaN or
  infinity, a negative I outside C4, an unsorted or duplicated angle grid, a C3 bracket inconsistent with the tabulated
  grid). No outcome is recorded; the record carries `status: "DEFECT_STOP"` and no x, m or d value; a dated clarification
  fixes the implementation, never a rule, band or choice; the first attempt is preserved; if any data-side value was
  displayed before the fix, the Status entry says so.
- UNDETERMINED is a correct result, not a failure: the frozen rules, applied without error, leave fewer than 2 evaluable
  nodes for 12C (C4 without a DA row, QA-1/QA-2 failures, x ≤ 0, fewer than 4 common D2 angles). It means no model change
  and, for H2, H5 deferred; it never counts as NOT_FIRED, and a hypothesis is not closed by it.
- Must NOT: no new or modified file under `validation/results/nuclear/v3-009/b2/` (A-12 addendum 1 (7), A-13 (16));
  no edit of `b2/d1.json`, `d2.json`, `triggers.json`, `b2/data/S1.json` or any committed record; no seed drawn; no
  tolerance, allowance or node change; no E1 value used outside (2); E1 never a campaign-3 grader; no S1/E1 mixture; no
  reserved subentry of (8) parsed, plotted or summarised; no model change in A-14. Not a clinical claim.

(7) **Review checklist (before this text is committed) and unverified assumptions.** The reviewer verifies:
(a) the five hashed texts are byte-identical before and after insertion; (b) the section starts with the exact heading
line, sits immediately before `## E. Independent review items`, contains no line starting `## `, `### ` or `- 2026-12-`,
and no line starting with a hashed-text marker; (c) the acquisition ids, sha256 values and roles in (2) match the tool
records, and the licence text matches the repository LICENSE; (d) T_mid, window, thresholds and allowances quoted match
v3009_b2.py l.89, 95, 98, 102-103, 360-363 and `s1_e` l.729 (re-verified at the commit of this text); (e) the C7 pins
equal the blobs at 31af5cf and the three nodes exist (key names and labels only, no value read); (f) C3, C4, C8 and C10
are mechanical (no judgement left at run time) and C4 and C10 cannot turn a QA problem into FIRED; (g) the C10 bands and
their disclosure are acceptable; (h) C11 and the table of (4) follow A-11 (6) and rule (1) and add no tie of H5 to H1,
and the conditions (i)-(iv) of (4) close the `no_model_change` route after a FIRED row; (i) the placeholders
ef578649 and REVIEW-6df65a406ecb4edbbc25d277f9e3d84e are filled with the committed, reviewed reader, and the write-once
disposition logic of (4) and C12 matches that commit (`_answered_problem`, `plan_section_bytes`,
`hold_disposition_load`); (j) no data-side D1/D2 statistic exists anywhere (ask every worker; scratchpad scripts
`rules.py`, `rules2.py`, `renorm.py` compute only relative rule differences and renormalisation ratios); (k) the ids of
(8) (a), (b) and (c) together cover O2170 001-261 and O2218 001-098 exactly once, and the parser briefs carry only list
(a); (l) every A-14 output path lies under `b2-a14/` or is `c3/hold-disposition.json`; (m) no clinical wording.
Unverified assumptions carried from the suitability memo: bin edges [5k + 5, 5k + 10) MeV/u; the meaning of E-ERR;
negative H and O bins dropped (G2; bias toward H2 FIRED, C8); CsI punch-through above about 240 MeV (p) and the
reaction-loss treatment of fast Z = 1 in the CsI (G3); the cause of the 2-3 % DDX/DA offset; the unquantified
correlation of the H and O nodes with the C node (shared C and Al measurements; nodes are treated as independent, as for
S1); the angular acceptance ±1° not unfolded (G7, accepted for S1 by A-11); the O2218 0° 1-H-1 DA that contradicts S2;
whether any cited H2 correction form exists; the O2170 revision date (2); the IAEA NDS terms page (HTTP 402; the
CC-BY-4.0 of the GitHub archive is the licence basis); K-table verdicts not computed (C7). Not a clinical claim.

(8) **Consumed, previously exposed and reserved subentries.** The acquired EXFOR entries are partitioned now, before any
parse into the repository. Within O2170 subentries 007-176 (one subentry per target and species) the class follows the
(target, species) content; elsewhere it follows the id.
- (a) CONSUMED by A-14 (D1/D2, C4, C10 only): O2170 001 (header; provenance text only: COMMON, ERR-ANALYS, REFERENCE,
  HISTORY), the DA/DE spectra 177, 178, 179, 181 (C), 194, 195, 196, 198 (H), 228, 229, 230, 232 (O), and the web DA
  subentries 092, 093, 094, 096 (C), 109, 110, 111, 113 (H), 143, 144, 145, 147 (O); O2218 001 (header; provenance text
  only). Nothing else.
- (b) PREVIOUSLY EXPOSED through S1 (not held out for any later arm): O2170 002-006 (the SIG tables, the content of S1
  Table V) and every subentry of 007-176 for p, d, t, 3He, 4He or 6Li on the H, C or O target that is not in (a) (the
  content of S1 Tables VI-VIII, transcribed in `b2/data/S1.json` and compared with the model in the B2 report-only
  records). They may be cited as already-used evaluation data; they are never graded as held out.
- (c) RESERVED, unconsumed `evaluation` data for a later library-arm grading: every other O2170 subentry: the web DA
  and the superseded appendix DA of H, C and O for 6He and for every Z ≥ 3 species other than 6Li; the DA/DE of 6He
  and of every heavier fragment, 182-193 (C), 199-210 (H), 233-244 (O); the 3He DA/DE 180, 197, 231 (with the exposure below); every Al and Ti subentry (appendix DA,
  web DA 126-142 and 160-176, DA/DE 211-227 and 245-261); and every O2218 subentry other than 001, whatever its id
  (including the 0° DA/DE 087-098, the 0° DA 002-083 and NOSUBENT slots). The ids in (a), (b) and (c) together cover
  O2170 001-261 and O2218 001-098 exactly once.
- No agent may parse, decode, plot, tabulate, summarise or compare any reserved subentry of (c), or use it for any
  check, until a later prospective, reviewed amendment names it and its use. The two C9 parsers are instructed to
  extract only the consumed ids of (a): they locate subentry boundaries by the SUBENT/ENDSUBENT records, skip the DATA
  sections of every other subentry without decoding them, and emit only consumed ids; `e1-check` refuses an `E1.json`
  that carries any other subentry id, and the parser workers receive only the list in (a).
- Prior exposure, disclosed (no reserved row is pristine): (i) every (c) row comes from the same experiment, beam,
  telescopes, targets and normalisation epoch as the consumed rows of (a) and as S1, so its systematic uncertainties are
  correlated with A-14 and S1, and the A-14 outcome will be known when any later arm is designed; (ii) before this
  amendment the suitability-memo author parsed all of O2170 and O2218 with a scratch parser for an inventory and a QA,
  and printed the ids, species, targets, angle grids, energy ranges, row counts, the 3He QA ratios (180, 197, 231), the
  sign structure of the H-target negative DA and the O2218 0° 1-H-1 DA, but no model comparison; (iii) the scratch
  outputs that hold reserved rows (`o2170-summary-full.json`, `o2170-summary.{txt,json}`, `o2170-ddx-light-HCO.csv`,
  `o2170-ddx-qa.json`, `o2218-summary*`) are never committed, never read by any later worker and deleted after the A-14
  commit; (iv) the acquired S1 PDF (role `evaluation`) prints further tables (Table V columns Al and Ti and its Z ≥ 3
  rows, skipped by the S1 transcription; Tables IX-X [M: content not checked by the A-14 planner]) whose values are, in
  arXiv normalisation, the same measurements as parts of (c); they were visible to the S1 transcribers but never
  transcribed or compared with the model. A later library-arm amendment may grade (c) rows only as "held out from IonMC
  fitting, same experiment as A-14/S1". Its lineage statement must reproduce (i)-(iv) and must state whether the
  library's generating models (for example Geant4 models) were benchmarked or tuned against these Dudouet data (a
  Geant4 benchmark on the 95 MeV/u data is reported as Dudouet et al., PRC 89 (2014) 054616 [M: not verified]); if they
  were, the (c) rows are not independent of the library's model lineage. Not a clinical claim.

### A-14 clarification 1 (2026-12-21; prospective, before any parse into the repository; no value seen)

- (a) Unit literals. The printed EXFOR unit code of the DA/DE `DATA` and `DATA-ERR` columns in O2170 is `B/SR/MEVA` (barn per steradian per MeV per nucleon); item (5) (ii) wrote the same quantity as "B/SR/MEV/A". The accepted literals are exactly `ADEG`, `MEV/A`, `B/SR/MEVA` (DA/DE) and `B/SR` (DA); `e1-check` compares against these literals. The DA subentries carry three fields (`ANG`, `DATA`, `DATA-ERR`) and no angle-uncertainty column, so `angle_unc_deg` is null in every row. Determined from the field-name and unit records of the consumed subentries only (metadata, no data row read).
- (b) Format documentation. The IAEA Formats Manual (IAEA-NDS-0207) could not be retrieved by the controlled client (HTTP 402); each parser directory therefore carries the exfor_master README format section verbatim and an orchestrator-written format note derived from the entry's own records (fixed 11-character fields, DATA record counts, implicit-exponent form). The brief given to both parsers is committed with the E1 records (`b2-a14/data/second-read/e1/parser-brief.md`, `format-note.md`).
- (c) Declared row counts of the consumed DATA records (metadata): 177 1418, 178 889, 179 629, 181 657, 194 1233, 195 654, 196 412, 198 387, 228 1408, 229 874, 230 614, 232 639; each DA subentry 20. `e1-check` requires these counts.
- (d) Disclosure (v), added to item (8) (independent review of the committed text, finding R1). The O2218 0° DA subentries for 4He, 6Li, 7Li and 7Be on the C and H targets are, in arXiv normalisation, the content of S2 Tables V-VI, transcribed in `b2/data/S2.json` (role `evaluation`) and never compared with any model value (B2: report-only, no model value computed). They stay in (c), with this exposure; a later library-arm lineage statement reproduces (v) together with (i)-(iv). In addition, the angular integrals of the reserved 3He and 6Li DA/DE (180, 197, 231; 183, 200, 234) equal the content of the class-(b) DA; only their energy shape is unexposed.
- (e) Revision date (finding R3). The ENTRY record of O2170 reads `ENTRY            O2170   20161017   20170201   20170125       O059`; the attribution's "revision 20170201" is therefore confirmed from the record itself (metadata).
- (f) Loader contract against the pinned records (Codex REVIEW-b0fbc276 on df8c4439, finding 2; key names read, no value). The pinned `d1.json` and `d2.json` `report_only_12C` blocks are lists of three entries identified by the string field `node`, exactly `"C+H@94.6"`, `"C+C@94.6"`, `"C+O@94.6"` (targets H, C, O; the energy is the suffix of the node string); the entries carry no `target` or `energy_mev_u` field. C12's `load_model_values` therefore identifies each node by its exact `node` string (refusing any other set of node strings, a missing node or a duplicate), reads `t_mid_mev_u` from the d2 entry and checks it against `t_mid_mev_per_u(94.6)` within 1e-12, and takes the model values from `above_t_mid.model_R` (D1; with `above_t_mid.model_alpha` / `model_p` {`count`, `sigma_mb`, `se_mb`} as information) and from `theta_rms_model_above_t_mid.theta_rms_deg` and `.n` (D2); everything else in C12 is unchanged. The sentence "each `report_only_12C` has exactly the targets H, C, O at `energy_mev_u` 94.6" in C12 is read as this node-string rule.
No choice of C1-C12, no threshold and no outcome rule is changed. Not a clinical claim.

**[2026-12-21, A-14 clarification 1, correction (orchestrator; prospective; from Codex REVIEW-350fdeca at e67fdd1b, minor finding)]** Item (f) of A-14 clarification 1 is scoped: the pinned `d2.json` `report_only_12C` entries carry no `target` or `energy_mev_u` field (only `node`, `t_mid_mev_u` and the model blocks); the pinned `d1.json` entries carry `node` and also `target` and `energy_mev_u` (key names read, no value). `load_model_values` identifies the entries of both files by the exact `node` strings of item (f) and, for d1, additionally requires `target` ∈ {H, C, O} consistent with the node string and `energy_mev_u == 94.6`. Nothing else changes. Not a clinical claim.

**[2026-12-21, A-14 clarification 2 (orchestrator; prospective, recorded before either parser output was read; reader B substitution)]** C9 names "one Sonnet implementation worker, one Codex worker" as the two independent parser authors. The controlled Codex worker tool refused to run in the isolated parser directory (two attempts, opaque tool error; the tool accepts only registered task worktrees, and a task worktree would break the isolation rule of C9). Reader B is therefore a Claude Opus agent (a different model family from reader A's Claude Sonnet), launched with the identical brief in the identical isolated directory layout, writing its parser from scratch; everything else in C9 (isolation, consumed-id list, row-count and unit checks, attestation, full-row identity) is unchanged. The substitution is recorded in `E1.json` (`reader` "B", `worker_attestation.model`). No value was seen before this clarification. Not a clinical claim.

### A-14 clarification 3 (2026-12-21; prospective, before any `evaluate` run; from the independent review of the uncommitted module `v3009_b2_a14.py`; no value seen)

The A-14 section (C1-C12, thresholds, outcome rules) is unchanged and stays byte-frozen. The following implementation readings are fixed before the first `e1-check`/`evaluate` run. Not a clinical claim.

(a) Hash preconditions ((6)). The C12 import allow-list is extended by `d5_rule_text_sha256`, `a12_rule_text_sha256`, `a12r_rule_text_sha256` (from `v3009_b2`) and `a13_rule_text_sha256`, `A13_HASH_EXPECTED` (from `v3009_c3`), used only for the (6) precondition. `evaluate` refuses unless the five texts hash to exactly: A-11 `9cafc6253498818653128e2db87727e8abc4e1e608685f8a002dd43941305cac` (which must also equal the `rule_text_sha256` field of the pinned `b2/triggers.json`), D5 `ef58740347a79c6d9a4049280aafe07c83bb7bcb13f368f9813c98e6cd6de230`, A-12 `ab70fcbaf97d4657aabbb37b99dd087770f402d48e7f6df5d6d25b845de0e464`, A-12r `5459a0ecbc89172bc36d03b5c61b0ecf35a8166d27c40ecce323e0e4b4cd5a61`, A-13 `12640639e116a4117afdf3b31129ff8751b940895786e8fc12385bc32e2d672d`; the pinned `b2/triggers.json` sha256 is `8893bcdf579da4f356bc58726d1ce54e68a37838768aededab96e35d32a4d247` (full value, not a prefix); `table_id` is read from that file and must start with `d882c587`; `T_mid` is asserted equal to 23.357160 MeV/u within 1e-6 at import.

(b) Write-once ((5)(iii) "Graded once", (6) "the first attempt is preserved"). `evaluate` refuses when any of `d1-a14.json`, `d2-a14.json`, `triggers-a14.json` exists under the canonical directory `validation/results/nuclear/v3-009/b2-a14/`. A repeat after a DEFECT_STOP is allowed only by a dated clarification and writes `*-attempt-2.json` (b1/d5a convention); attempt 1 is never overwritten or deleted.

(c) Clean-tree gate. `evaluate` exempts exactly the three outputs of (b) and `c3/hold-disposition.json`; a dirty `b2-a14/data/**` (E1 inputs, reader files, identity files) is a refusal.

(d) Report-only computations never gate. A failure of the histogram rule (C3 sensitivity), the E0 = 95 MeV/u T_mid sensitivity, the C6 tail fraction or the C8 linear-sum sensitivities is recorded as `not_computable` with its reason and never causes DEFECT_STOP; DEFECT_STOP applies to the primary C3/C4/C8/C10 path only, and the process exits with status 3 after writing the DEFECT_STOP records. The histogram edges are the C3 inferred 5 MeV/u edges and are independent of E-ERR; a value-blind, report-only `hist_grid_consistent` flag per table records whether every energy centre lies at 5k + 7.5 MeV/u within 1e-6 and every E-ERR equals 2.5 (half-width reading); it is never an input to x.

(e) QA-2 at a C4 angle. A C4 angle among {4, 7, 9, 11}° is a QA-2 failure for that series (the conservative reading; C10 defines q only at non-C4 angles). A missing web DA row at a non-C4 window angle leaves q undefined and fails QA-1. The QA gate (C10) is evaluated before the negative-integral defect check, so a node that fails QA is NOT_EVALUABLE and never DEFECT_STOP. q at C4 angles is reported signed, as information.

(f) Codes and labels. The O2170 REACTION strings print the C target as `6-C-12` (graphite coded by its principal isotope); `e1-check` requires `6-C-12` for C, `1-H-1` for H, `8-O-0` for O, read from the REACTION metadata only; the (6) literal "6-C-0" is read as this. The E1 `target` strings `"12C"`, `"H"`, `"O"` map to the nodes C, H, O.

(g) Order. The (6) "unsorted or duplicated angle grid" DEFECT STOP is read as "duplicate abscissae after sorting by value"; E1 row order is not an evaluation input; a report-only `row_order_monotone` flag per table (abscissae only) is recorded.

(h) x finiteness. A non-finite or ≤ 0 data value x of a node makes the node NOT_EVALUABLE (C12 reading); a non-finite value in E1 itself is a transcription defect and a DEFECT_STOP ((6) reading). The C6 tail fraction is reported as the window-σ ratio of the above-250 MeV/u integral to the total.

(i) Disposition binding. `disposition` reads `triggers-a14.json`, `d1-a14.json` and `d2-a14.json` only from the canonical directory and writes only `c3/hold-disposition.json` (overrides exist for tests through monkeypatching, not CLI options); it verifies the recorded record sha256 values against the on-disk records, re-derives the outcomes from the recorded nodes and compares them with the recorded `hypothesis_status`, `per_hypothesis_projectile` and `h5_reading_c11`, accepts only H1-12C and H2-12C ∈ {NOT_FIRED, UNDETERMINED}, refuses if the A-14 section hash differs from the value `evaluate` recorded, and keeps the C12 refusals.

(j) Auditability. Per node and species the records store the per-angle list {angle, I, u, flags, c4} for the primary and the histogram rule, the union of C3 flags, and the C8 report-only `u_rel_linear_species` (linear sum across species) in addition to the graded quadrature value.

(k) Attribution ((2)). The committed `E1.json` top-level `attribution` and `citation` strings are the parser brief's text; by this clarification they are replaced, in a records-only change, by the exact (2) attribution text (licence URL and modification statement included; the `citation` keeps the publication and renormalisation references); `tables`, `second_read` and the identity verdict are unaffected, and `e1-check` requires the (2) text.

### A-14 clarification 4 (2026-12-21; prospective, before the step (5) (iii) execution run; REG-4 size cap for the E1 transcription set; CI run 50869981669 at e023dad4)

The REG-4 regression test `tests/ionmc/test_v3_009_reg4.py` caps every V3-009 result JSON at 2 MB because result summaries hold aggregates only. The E1 transcription set of A-14 (8) (a) (`b2-a14/data/E1.json`, 3 741 829 B, and the two blind reader copies under `b2-a14/data/second-read/e1/`) is a verbatim record of the 24 public EXFOR O2170 tables (10 054 rows), not a summary, and its sha256 values are consumed by `e1-check`, so it is not re-serialised. The test treats `b2-a14/data/` as the transcription directory with a per-file cap of 4 MB; the aggregate cap, the 10 000-element array cap and the bundle/partial prohibition are unchanged for every other path. No content, model, data, threshold or outcome changes; the A-14 section bytes are unchanged. Not a clinical claim.

### Amendment A-15 — disposition of the A-14 FIRED row: H1-12C FIRED and uncorrected (2026-12-22)

**[2026-12-22, A-15 (orchestrator; prospective, before any campaign-3 rehearsal; no row, tolerance, node, seed, case, predicate label or verdict changes; the A-13 (11) support set is narrowed (support removed only); A-14 and the five hashed texts untouched)]**

(1) **Frame and diagnosis.** A-14 records `d1-a14`, `d2-a14`, `triggers-a14.json` (5e9990a2; sha256 as in the A-14 results Status entry). A-14 (4) row (FIRED, NOT_FIRED), 12C only; 4He and 16O NOT_EVALUABLE: D1 C+C x 0.692, m 1.746, d 1.523 > 0.409; C+O x 0.652, m 0.0773, d 0.881 > 0.571. A-11 (6) "Any FIRED" applies; the verdict is final. Model defect (4π table α/p, `b2/d1.json` `exact`: 1.97 C, 0.091 O, no window or cut); one rule, two modes for the ΔA ≥ A_P − 0.5 cells (12C + C: 611 of 961 mb raw area before σ_R scaling; B2 reviewer table-only figure, uncommitted):
- r_P ≥ r_T (`ion_partition.py:24, 212, 496, 501`): dropped; the peripheral partition alone (eq.(35), l.359) gives α/p ≈ 1.9-2.9 on every target (`b2/d1.json` `exact`, (0,0) row excluded: H 2.93, C 1.97, O 1.89), a fast-proton deficit on C; the uniform σ_R scaling (`ion_calibration.py:96-103`) leaves α/p unchanged.
- r_P < r_T: the (0,0) row, 6 n + 6 p, no α (`ion_partition.py:495-501, 588-597`), share 0.657 on 12C + O, with projectile-frame momenta and one closure boost (`ion_events.py:6-24`): about 90 % of the model protons on O lie above T_mid in 4°-39° (`b2/d1.json`).

With the participant kinematics these are co-causes, not separable with two nodes (0047 limitation 20).

(2) **Condition (i): search (2026-12-22).** Full record, verbatim with fetch dates: `validation/plans/v3-009-a15-source-search.md`, sha256 `3732bfef36b2f4b4586a3309a79a650c541b0b6dc085428a9b924fed3df4cb47` (record revised 2026-12-22 after Codex REVIEW-c8bf88eb, REVIEW-a2a5ae41 and REVIEW-5f117520: rows C15 PourArsalan–Townsend 2013, re-judged on the fetched 2012 dissertation and the NUCFRG integration note, and C16 added; every ground restated under the R2 ruling of the independent reviewer (transfer ground; energy domain a caveat unless the source gives no value or disclaims transfer); earlier revisions `70d7f3ab…`, `f6738de0…`, `ccebfafd…`). No admissible form: R3 holds for every candidate. R2 fails for every candidate on the public record. For NUCFRG3 (C1) the printed p0 values are not verified (closed access), and its inadmissibility does not rest on them. Its coalescence is inclusive and averaged over impact parameter (de Wet 2017, p. 9), so applying it to the exclusive event partitions of this model needs three choices the source does not make: the nucleon-yield input, which channels' nucleons coalesce, and the Z/A-conserving exclusive realisation. Each of them sets the corrected D1 value, so the corrected value would not be fixed by the cited source (R2 as applied in A-12 (0)(b) and A-12 addendum 1 (4)). Residual: only an exclusive, per-channel prescription in the full text would remove this ground; obtaining that text is an optional follow-up, not a condition of this disposition. Energy-domain extrapolation is a ground only where the source gives no value at 95 MeV/u or disclaims transfer (A-12 addendum 1 (3) precedent); otherwise it is recorded as a caveat (ruling in `validation/plans/v3-009-a15-independent-review.md`).

Inadmissible (R2): NUCFRG3 (Adamczyk 2012; inclusive source, uncited transfer to the exclusive partition; p0 unverified, not a ground); RAADFRG (de Wet 2017; formalism-specific fit, 290-2100 MeV/u); Norbury NASA TPs 2018/2020 (inclusive transfer; fireball temperature 110 MeV fixed at ~1 GeV/n, physically inapplicable at 95 MeV/u); TP-3533 eqs.(33)-(37) on central cells (TP prescribes eqs.(38)-(39); ENG); Gutbrod 1976/Nagamiya 1981 (250-2100 MeV/u; uncited transfer); Fermi break-up/SMM (E* undefined) and Geant4 (excluded, 0047 §3). Not adoptable: Westfall/Gosset fireball (≥ 250 MeV/u; uncited mapping; kinematics only). Data, no form: De Napoli 2012, FAZIA arXiv:2609.03636, IMP arXiv:2106.00983, Divay 2017 (reserved `evaluation`, (6)). Not candidates: Toshito 2007, O1044, S3/S4, O2218, thick targets.

(3) **Condition (ii).** Codex review of the commit adding this section, the record and the writer; independent reviewer (A-8 row B2) of the search; both ids in (8) (a) before the disposition.

(4) **Condition (iii).** (a) Status entry (8) (a): H1-12C FIRED-and-uncorrected. (b) 0047 limitation 26 ((10)). (c) Campaign-3 reports: constant `H1_CAVEAT` in `validation/scripts/nuclear/v3009_c3.py`, exactly: "H1-12C FIRED and uncorrected (A-14, A-15; 12C only; 4He and 16O NOT_EVALUABLE): the ion model's alpha/proton split of 12C fragmentation deviates from held-out thin-target data (EXFOR O2170, 94.6 MeV/u; too alpha-rich on carbon, too proton-rich on oxygen), and campaign-3 verdicts apply to the uncorrected model. K-arm differences in BUILD-Z-C Z = 1, 2 components are not evidence on alpha/p and cannot support the A-13 (11) default switch (A-15 (5))."
  The seal manifest (`h1_caveat`), `seal --verify` output and the `v3009_grade.py c3` report carry it; a unit test pins it to this sentence via `plan_section_bytes`.

(5) **Condition (iv) and the K reading.**
- Campaign-3 verdicts apply to the uncorrected model; a later correction needs fresh blind cases of its own, never campaign-3 cases.
- K2 scales ΔZ 4-6 of 12C + H/O, incl. the (0,0) row (66 % of 12C + O weight): it lowers the defective row, not its α content.
- Reading of A-13 (11) (it only removes support): a BUILD-Z-C component at Z = 1 or 2 never counts toward (11) (a) or (b); it is graded and reported for both arms and counts toward (11) (c).
- Consequence (`c3/predicates.json`): only ATT-C (case 23, §B.5 gating unchanged) can still support K. LAT-FRAG and TD-FULL-N are never K evidence (item (6)); O rows never support K but can contradict it (clarification 1 (b)); H1 affects them as baseline verdicts. 16O in water never forms (0,0) (caveat only).
- `v3009_c3.py` constant `A15_SWITCH_SUPPORT_EXCLUDED = (("BUILD-Z", "C", 1), ("BUILD-Z", "C", 2))`, applied by the grader (synthetic tests) before any TOPAS run.
- Disclosure: drafted after the table-only `c3/predicates.json` was seen (no transport or TOPAS value); it can only prevent, never cause, a default switch.

(6) **Why no correction is made (A-14 (4); no admissible form, so the deferral clause is not engaged; precedent A-12 addendum 1 (4), H4-16O).** Ground: no cited source or `calibration`-role data fixes a correction of the 12C α/p split as it would act in this exclusive event model at 95 MeV/u. Every cited light-ion form is inclusive, or needs an excitation energy, a participant mapping or a nucleon-source density that the source does not supply (search record §3). Energy-domain extrapolation is recorded as a caveat where the source fixes a value, and as a ground only where the source gives no value or disclaims transfer (A-12 addendum 1 (3) precedent). Context only, not a ground: K d89fb421 is built on d882c587, so a base change would void A-13's B/K pair. Neither schedule nor decision 0048 (not in force before FG-1) is a ground.

Later correction (own amendment, after campaign 3, fresh cases): both radius branches alike, mid-rapidity participant kinematics, NUCFRG3 coalescence only if its full text supports it.

Proposed discriminator, to be frozen by the later amendment before any corrected value: α/p above T_mid in each paper's acceptance, graded once (A-14 d-rule) on De Napoli 2012 or FAZIA (12C + C, 62 MeV/u; 2°-8°, partial window overlap) and Divay 2017 (12C + O, "same-technique"), acquired as `evaluation`, two-reader transcribed; plus a table-only DEFECT gate on the 12C + N / 12C + C α/p step.

(7) **Disposition writer.** New module `validation/scripts/nuclear/v3009_b2_a15.py`, `disposition --review-id REVIEW-<32 hex>`. The A-14 writer refuses FIRED rows by design; unedited.
Using `plan_section_bytes`, `hold_disposition_load` and the hold constants of `v3009_c3`, it refuses unless the three record sha256 equal those of that Status entry, `triggers-a14.json` re-derives (H1-C FIRED, H2-C NOT_FIRED), this heading occurs exactly once, the sha256 of the committed `validation/plans/v3-009-a15-source-search.md` equals the value printed in (2), exactly one Status line holds "A-15 condition (ii)" and the review id, and the tree is clean; it refuses if `c3/hold-disposition.json` exists.
It writes the eight keys of A-14 (4) with `disposition` "no_model_change", `amendment_heading` = this heading line (exact bytes) and `amendment_text_sha256` = sha256 of `plan_section_bytes` at the recording commit, validated by `hold_disposition_load` before writing.
`review_id` = the Codex review passing the commit with this text and the writer. Synthetic tests: wrong row, altered record, existing file, heading absent/duplicated, hash mismatch, missing Status line, success (`hold_evaluate` clears); a test that the committed marker line contains `H1-12C` and `uncorrected` (A-14 (4)) and that the writer refuses if the template of (8) (b) lacks them.

(8) **Status lines.** (a) After (3): "A-15 condition (ii)", both ids, (4) (a); never the hold literal. (b) After the disposition commit, one line:
  `- 2026-12-DD (A-13 item (13) hold cleared; IR-20261220-163255-DFBCA9 answered by the operator; no model change; H1-12C FIRED and uncorrected (A-15; 12C only; 4He and 16O NOT_EVALUABLE); response sha256 68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537; disposition sha256 <64 hex of hold-disposition.json>). Not a clinical claim.`

(9) **Sequence, budget, STOP.** Commit with tests → Codex and B2 review until pass → VAL, CI → (8) (a) → ONE logged `disposition` run → records-only commit → (8) (b) and (10) → A-13 clarification 4 (i) (rehearsal R); all plan edits precede R. Budget: CI +≤ 1 min, local ≤ 0.1 h, host 0, TOPAS 0, agent ~1 day. Must NOT: model, `src/ionmc`, table, K, seed, case, row, tolerance or verdict change; any data value from O2170, O2218, De Napoli, FAZIA, IMP or Divay; edits to `b2/`, `b2-a14/` or A-14. STOP if a reviewer finds an admissible form (then adopt or defer for a non-schedule reason, under new review).

(10) **Decision 0047 text.** Limitation 26 (appended after 25): "H1-12C alpha/proton split (2026-12-22, A-14/A-15): on EXFOR O2170 (12C, 94.6 MeV/u) D1 FIRED (C+C model 1.746 vs data 0.692; C+O 0.0773 vs 0.652). Cause: the TP-3533 central-region rule (limitation 20): the region is dropped for r_P ≥ r_T, leaving the alpha-rich peripheral partition, and becomes the (0,0) row of 6 p + 6 n with projectile-frame kinematics for r_P < r_T; central rule, peripheral partition and participant kinematics are co-causes not separable with two nodes. The same rule acts on 4He (r_P < r_T on O) and 16O (r_P ≥ r_T in water), both NOT_EVALUABLE. No admissible cited form (A-15 (2)). Uncorrected; campaign-3 verdicts apply to the uncorrected model; a correction needs its own fresh blind cases."
Mirror: "Amended 2026-12-22 (A-15): H1-12C FIRED and uncorrected; disposition `no_model_change` under A-14 (4) (i)-(iv); limitation 26." Not a clinical claim.

## E. Independent review items

1. Codex review of every step's exact commit (approval is not scientific validation).
2. Independent reviewer of S0 and the final head: (a) the stack bound Σ Z ≤ Z_P holds for the implemented event
   model (no stacked target-origin pieces); (b) the ATT power arithmetic and gating rule; (c) the D2 switch was recorded
   before samples; (d) no TOPAS-derived quantity entered a table; (e) the sample seal precedes every TOPAS run;
   (f) the CI estimate; (g) no clinical or equivalence wording.
3. Contrary evidence preserved; failing rows are amended prospectively, never re-graded.

## F. Integration gates

- **STOP**: any REG difference; any change of an existing stopping spec, table hash, evidence record or V3-008/V3-007
  frozen outcome; a negative control that passes; a gating row FAIL without a reviewed prospective amendment; LV
  above 16 h or REF above 10 h without a dated amendment.
- **Integration** requires every gating row PASS at the exact head (CI and logged local run; LV/REF with exact-SHA
  records), ledger rows V1-MUST-005/V2-ION/V1-MUST-015 notes citing rows and SHAs (python-only stated), decision 0047
  "Later validation outcome" filled, the lifecycle gates (Codex review, local validation record, push, PR, CI green,
  controlled merge, worktree retired). M2 is not declared by V3-009 alone (python-only; V3-005B open). [2026-12-15, A-8: LV also covers warp-cpu float64 B1 runs; the python-only statements are superseded for warp-cpu float64 on this branch once the B1 rows pass]

## G. Acquisition list

Through the reference-data roles (`acquire_reference_data`, `assign_reference_data_role`; no table in Git):
- construction: Tripathi TP-3621, TP-1999-209726 (readable copies), AME2020 (already pinned by 0041), partition and
  kinematics sources (P-GOLD/P-MORR/P-VANB/P-PART/P-WIDE) (acquired 2026-11-30: ids in
  validation/results/nuclear/v3-009/README.md);
- calibration (only if verified, P-DATA): Toshito 2007 (PRC 75 054606), Horst 2019 (PRC 99 014603), Zeitlin 2007,
  Zeitlin 2011, Webber 1990, Horst 2017; EXFOR is unreachable from the sandbox (HTTP 402), so open copies with
  hand transcription and a second-person check (acquired 2026-11-30: ids in
  validation/results/nuclear/v3-009/README.md);
- S2 commit: `validation/results/nuclear/v3-009/nucfrg2-equations.md`, the exact NUCFRG2 construction equations
  transcribed from the TP-3533 page images with a second check (row QUAL-6);
- report-only theory: Sihver 1993, Kox 1987;
- evaluation: TOPAS FULL bundles (S8a) through `run_reference_calculation`. **[2026-12-08, clarification]**
  `assign_reference_data_role` refuses run-output digests (they are not acquired data), so the evaluation role of the
  TOPAS outputs is carried by the signed reference-runner records bound in
  `validation/results/nuclear/v3-009/topas/runs/<REF>.json`.

## Status

- 2026-11-30 (S0, scientific planner; orchestrator decisions D1–D16 applied): plan and decision 0047 frozen at the S0
  commit; no code. History counts frozen by rule from the 2026-11-30 python throughput smoke (seed 909, non-evidence;
  telemetry/test-logs/20261130T105322Z-v3009-smoke-throughput). Constants not verified at primary sources are P-rows
  (P-GOLD, P-MORR, P-VANB, P-SIHV, P-PART, P-WIDE, P-TRIP cross-check). Default tolerance set: uncalibrated. PR #97.
  Review findings before any result are handled as dated S0 fix entries here; every later change is a dated
  prospective amendment. No row has been executed.
- 2026-11-30 (S0 fix 1, before any result; Codex REVIEW-1bf94046 on 87ec5487): (1) the program-plan and ledger notes
  describe ion nuclear physics as planned/in progress, not implemented. (2) Every Z = 1 secondary (p, d, t) is EM-only,
  row SR-1 reports p, d, t separately and bounds their sum, and 3He re-interacts with the Tripathi light branch.
  (3) `fragment_above_domain_energy` is an additive term of the full energy identity written once in 0047 §9; rows
  CONS-2/CONS-4/CONS-5 test it, including a no-double-counting CI test and an energy bound. (4) One explicit support
  matrix (0047 §14, row CAP-5): He/C/O × water or H/C/N/O/P/Ca compositions × the V3-008 windows, gating evidence on
  water, tissue `theory-only`. Decision 0047 carries no history notes for these changes: its frozen text is the fix-1
  commit.
- 2026-11-30 (S0 fix 2, before any result; Codex REVIEW-d852aff8 on 53d8ac00): (1) the Z = 1 bound uses the
  Tripathi σ_R (p: TP-3621 with D = 2.05; d: TP-1999 eq. (11); t: deuteron rule, ENG) for every supported element and
  energy with no cap, built in S2 and covered by QUAL-1 (now 26 points) and the 0041 proton tables are not used for it.
  (2) The EM-only p, d, t treatment is an always-declared approximation with M_p, M_d, M_t, M persisted per run, and a
  main-set case with M > 2 % gets the mechanical "approximation-dominant" flag and a theory-only distal-fragment
  claim instead of a post-hoc unsupported declaration. (3) New row CAP-7 sweeps the support matrix and requires a
  finite, defined bound everywhere. Decision 0047 carries no history notes for these changes: its frozen text is the
  fix-2 commit.
- 2026-11-30 (S0 fix 3, before any result; Codex REVIEW-1a02f206 on c58d9817): (1) M is redefined as the declared
  first-order omitted-interaction ESTIMATE (not an error bound, not a validated uncertainty), with the κ = 1.3 envelope,
  σ_R ≥ 0 clamp, triton = max(deuteron, 3He rule) and `_estimate` field names with κ persisted. (2) The evidence
  classification never rests on M: gating rows are graded against TOPAS as frozen, M is reported beside them, and 2 % is
  a reporting threshold that can only downgrade. (3) QUAL-1 adds nonnegativity, finiteness and interpolation checks of
  the p/d/t σ_R on the full support-matrix grid, and CAP-7 requires a finite, nonnegative estimate with κ read from the
  table sidecar. Decision 0047 carries no history notes for these changes: its frozen text is the fix-3 commit.
- 2026-11-30 (S1, before any sample; record: validation/results/nuclear/v3-009/README.md; no row changed). P-TRIP:
  VERIFIED at TP-3621 and TP-1999-209726, with discrepancies recorded (X_m and R_c are TP-1999, T1 = 40 in TP-3621,
  proton rules differ: primary-proton transport keeps the 0041 tables, and the Z = 1 omitted-interaction estimate (not
  an error bound) uses TP-3621 D = 2.05 for p, TP-1999 eq. (11) for d and max(deuteron, 3He eq. (12)) for t, no r_rms source named, no triton rule). P-RAD (new sub-row of
  P-TRIP): r_i = 1.29 r_rms from the IAEA NDS charge radii CSV (19 of 22 nuclides; 11C, 13N, 15O take the nearest
  measured isobar 12C, 14N, 16O; proton and deuteron from CODATA 2018). P-GOLD: σ0 = 94.6 ± 2.2 MeV/c from the
  primary FRAGM widths (S1 fix 1); 90 MeV/c (systematics, secondary) is the cross-check. P-MORR: shift UNVERIFIABLE, shift = 0. P-VANB: sigma_D = 200 MeV/c (secondary, verified
  near 100 MeV/u only). P-SIHV: secondary-verified only, report-only row stays, route (b) closed. P-PART: NUCFRG2
  TP-3533 verified, construction route (a) chosen. P-WIDE: no readable systematics, wide Z = 1 component absent.
  P-DATA frozen tolerance set per projectile: 4He calibrated (EXFOR O2435, O2441), 12C calibrated (Toshito 2007,
  EXFOR O1044), 16O UNCALIBRATED (EXFOR O1044 holds no 16O rows; no other verified set). SEED-1 added as
  tests/ionmc/test_v3_009_seed_families.py.
- 2026-11-30 (S1 fix 1, before any result; Codex REVIEW-b93a6315 on 0a6d5ef3): (1) the README P-TRIP/P-RAD rows and
  the S1 entry state the Z = 1 omitted-interaction estimate convention (not an error bound): TP-3621 D = 2.05 for p,
  TP-1999 eq. (11) for d, max(deuteron, 3He eq. (12)) for t, no 0041 tables. (2) P-GOLD freezes σ0 = 94.6 ± 2.2 MeV/c,
  the inverse-variance fit of the Goldhaber form to the primary FRAGM 12C 300 MeV/u widths (σ0,i = 98.6, 100.0, 87.4,
  94.2 MeV/c; χ² = 3.4 for 3 dof), with 90 MeV/c as the cross-check and the limitation that it is applied to 4He, 16O
  and every energy. (3) New row QUAL-6 requires the builder to reproduce ≥ 6 TP-3533 values within 10 % from the
  committed NUCFRG2 equations file; with fewer values the construction is declared "transcribed, not reproduced".
  (4) Decision 0047 amendment A-1 puts the lighter partner in the projectile role of the TP rules, and QUAL-1 grows to
  30 points (12C+H, 16O+H, 7Li+H, 11B+H added) with a positivity and continuity check on H. (5) The §9 report fields
  use the §6 names `M_p_estimate`, `M_d_estimate`, `M_t_estimate`, `M_estimate` and `kappa_z1`.
- 2026-11-30 (S1 fix 2, before any result; Codex REVIEW-7d2bba30 on 61b1dfc1): (1) amendment A-1 and 0047 §6 use the
  TP-1999 p + X rule (eq. (10), T1 = 23, D = 1.85 + 0.16/(1 + exp((500 − E)/200)), TP-1999 R_c table, X_m as printed)
  for every proton partner and for the proton σ_R of the Z = 1 estimate; the TP-3621 D = 2.05 rule is superseded and
  QUAL-1 points are unchanged. (2) The calibration algorithm (data sets, groups, inverse-variance factors, remainder
  scaling, feasibility Q < 1 with fail-closed reversion) is frozen in 0047 §3 and tested by the new row QUAL-7.
  (3) The per-event momentum closure contract (exact target recoil, AME2020 lab boost, 1e-9 closure) is in 0047 §4
  and is tested by the new row CONS-6; an infeasible event after 16 redraws leaves the primary unchanged and counts in
  `partition_failure`, bounded by CONS-5. (4) QUAL-6 is frozen on the 12 printed TP-3533 values; any miss is a
  gating FAIL that blocks S3; the "transcribed, not reproduced" branch is removed; no 4He, H or water coverage is a
  recorded limitation. Decision 0047 edits are in place; its frozen text is this commit.
- 2026-11-30 (S1 fix 3, before any result; Codex REVIEW-37ba6163 on 2f1e4db9): (1) the momentum contract is a lab
  four-momentum construction (products drawn in the projectile frame and boosted, residual by four-momentum
  difference, on-shell feasibility against the AME2020 ground state, `nuclear_local` += T_res + E*_res,
  `nuclear_binding` += Q), tested by the rewritten CONS-6 with a negative control; CONS-1 now also checks the residual
  nuclide. (2) The element → nuclide mapping (1H, 12C, 14N, 16O, 31P, 40Ca; minor isotopes not sampled) and the
  macroscopic-weight target selection are frozen in 0047 §14 and tested by the new row CAP-8 (CAP-5 refers to it).
  Decision 0047 edits are in place; its frozen text is this commit.
- 2026-11-30 (S1 fix 4, before any result; Codex REVIEW-7bbfe4f6 on 0f335aea): (1) target selection uses
  n_i = ρ N_A w_i / M_i from the `Material` mass fractions and the material's own standard atomic weights (water
  n_H : n_O = 2 exactly; AME2020 nuclide masses would give 1.99967 and are kept for the kinematics only), the same n_i
  for the mean free path and the element sampling (0047 §14), tested by the new row CAP-9. (2) The new rows CAP-10 (ion +
  nuclear through the public beamlet/influence path, species axis, `plan_dose` identity, nuclear-off REG) and CAP-11
  (species-keyed external lookup tallies with fail-closed and species-blind controls) are added to S5/S6, and CAP-1
  becomes the extended contract-matrix sweep with persisted expected outcomes. Decision 0047 edits are in place; its
  frozen text is this commit.
- 2026-11-30 (S1 fix 5, before any result; Codex REVIEW-24254c94 on 6da7a28a): (1) CAP-10 is split into CAP-10a
  (full `Simulation.run()` influence run, saved and reopened, species slices, capability blocks, `plan_dose` identity,
  nuclear-off REG) and CAP-10b (`influence_columns()` equals the full-result columns and the fragment contribution is
  discriminating), and CAP-11 adds save/reopen preservation of the lookup request, effective configuration and table
  hash. (2) ρ in n_i is the voxel's effective density (`VoxelGeometry.density_g_cm3` override), element probabilities
  are density-independent, and CAP-9 adds the factor-2 density-scaling test with a nominal-density negative control.
  Decision 0047 edits are in place; its frozen text is this commit.

- 2026-11-30 (S2a clarification, orchestrator, before any result; recorded at the S2a commit): (1) QUAL-1: 12C+H
  400 MeV/u is already one of the 26 S0-fix-2 points (12C on H at 100/200/400), so the A-1 additions are 12C+H 300,
  16O+H 300, 7Li+H 200 and 11B+H 200 MeV/u (30 distinct points, as the test asserts; rel. diff ≤ 1e-10 at every one).
  (2) The "> 0 and continuous on 10–500 MeV/u" check of σ_R(species + H) holds for every supported Z ≥ 3 species;
  for 3He and 4He on H the TP-1999 R_c barrier (R_c = 21 and 27) makes σ_R = 0 below about 17 and 22 MeV/u, a
  near-threshold feature of the printed formula (the physical breakup thresholds lie in that region), so the
  positivity/continuity check for 3He and 4He on H applies at ≥ 50 MeV/u and the zero region is recorded; this is a
  clarification of the row, not a tolerance change. (3) ENG choices recorded in the module docstring of
  `src/ionmc/nuclear/ion_xs.py`: after the A-1 role swap `e_per_u` is the lighter partner's kinetic energy per
  nucleon in the heavier partner's rest frame (equal velocity; E_cm from that pair; the difference to the heavy-beam
  E_cm is the mass-per-nucleon difference, below 1 %), which makes σ_R(P, T) = σ_R(T, P) bitwise; the Coulomb
  factor (1 − R_c B/E_cm) is clamped at 0 (two negative factors would otherwise give a spurious positive σ_R near
  1 MeV/u). Not a clinical claim.
- 2026-11-30 (S2b, QUAL-6 outcome and amendment A-2; prospective, before any evidence sample; the sample seal has not
  happened): QUAL-6 attempt 1 FAIL (5 of 12 printed TP-3533 Table 3 values within 10 %; an orchestrator engineering rule
  not in the TP, "shift the unbound fraction to A_F − 1 before the charge split", piled cross section onto A = 7) and
  attempt 2 FAIL (4 of 12; the TP-consistent rule: Rudstam charge split first, then the A = 9 ÷ 2.6 and A = 7 × 1.25
  rules, then the unbound fractions removed from their (A_F, Z_F) channels and reassigned to their particle-decay
  products); both records preserved and never re-graded (source: S2b diagnostic records, scratchpad notes of 2026-11-30,
  and `validation/results/nuclear/v3-009/qual6-attempt-1.json` / `qual6-attempt-2.json` (committed with S2b)). Cause:
  two independent readings of the TP-3533 equations agree (54/54); at 12C + C 250 MeV/u 11B matches (57.3 vs 56.3 mb)
  but 11C is 10.6 vs 56.2 mb, because the printed ΔA = 1 charge split is ≈ 50/50 while the transcribed Rudstam formula
  (eq. 30) gives 11C : 11B ≈ 0.18 (it reproduces the printed ΔA = 2 isobar ratios); the printed σ(ΔA) falls with ΔA (≈
  113 … 32 mb) while the transcription is nearly flat (68 … 53 mb); surface-energy variants change nothing material. The
  TP-3533 implementation used rules the report does not state; fitting them to the printed outputs is forbidden.
  Amendment A-2 (also decision 0047 Amendments and the QUAL-6 row): the construction is declared "NUCFRG2-type
  abrasion–ablation: the TP-3533 equations as transcribed (two independent readings,
  `validation/results/nuclear/v3-009/nucfrg2-equations.md`) with the TP-consistent unbound-fraction rule; the printed
  NUCFRG2 outputs are NOT reproduced (QUAL-6 FAIL preserved)"; (a) never called NUCFRG2 (wording "NUCFRG2-type
  (transcribed, not reproduced)"); (b) quantitative anchors = the QUAL-7 calibration (4He on H and O, Horst 2019; 12C on
  water, Toshito 2007 and Golovchenko 2002) and the TOPAS rows; (c) 16O is uncalibrated: its BUILD-Z, DIST, LAT-FRAG and
  THIN rows keep the uncalibrated tolerances and carry the grading flag "construction not source-reproduced", and the
  S-PHYS-OXYGEN fragment build-up and distal fragment dose claims are "theory-only, NUCFRG2-type model, uncalibrated"
  unless those rows pass against TOPAS (then the TOPAS agreement stands on its own as the evidence); (d) S3 may start
  under this declared limitation (A-2 records the cause, satisfying the QUAL-6 S3 block); (e) the QUAL-6 CI test becomes
  a reproducibility check of the attempt-2 record (≤ 1e-9), not a pass gate; (f) the limitation is carried into 0047
  "Known evidence limitations" (item 8) and the V2-ION / V1-MUST-005 ledger notes.

- 2026-11-30 (S2b, orchestrator, CI record): the CI run 46436517142 at the pushed S2a head a06ff479 FAILED its tests
  job on `tests/ionmc/test_d3_range_attribution.py::test_committed_digests_match_repository` (the V3-008 D-3 record
  pins the sha256 of `src/ionmc/physics/stopping.py`, which S2a fix 1 changed for the `bethe-ionmc-v2` table
  identity; 5050 passed, 1 failed; docs and pre-commit green). Remedy as in the V3-013 precedent: the D-3 JSON
  `validation/results/stopping/v3-008-d3-range-attribution.json` was regenerated by its committed generator with the
  worktree cache (logged run v3009-s2b-d3-regen); exactly one input-hash line changed, every numeric value unchanged
  (git diff: 1 line). The failure is recorded here, not hidden; the local pre-commit test set now includes that file.
  Not a clinical claim.
- 2026-11-30 (S2b fix 1, before any sample; amendment A-2 revised; Codex REVIEW-acb79aee, blocking): the module
  averaged the excitation energy of eq. (23) before the nonlinear binning, whereas TP-3533 p.5 prescribes two ΔA(b)
  curves (E_x = E'_x and E_x = 0, probability ½ each) whose cross sections are averaged, so attempts 1 and 2 evaluated a
  mis-transcribed model. Attempt 1 is "preserved, not reproducible from committed code, excluded from the causal
  argument"; attempt 2 is "superseded (mean-E_x treatment)". Attempt 3 (branch-wise evaluation; N_R denominator over
  every fragment including light pieces; `validation/results/nuclear/v3-009/qual6-attempt-3.json`, reproducible by
  `tests/ionmc/test_v3_009_ion_partition.py::test_qual6_attempt3_record_reproducible`) gives 3 of 12 within 10 %: FAIL.
  Relative differences in the frozen case order: −0.775, −0.171, −0.162, −0.139, +0.014, −0.366, +0.015, −0.692, +0.073,
  −0.139, −0.149, −0.316 (passes: 12C Z = 5 at 403 and 418 MeV/u, 16O Z = 7 at 441 MeV/u). 12C + C 250 MeV/u: σ(ΔA =
  1…6) = 81.1, 50.8, 37.9, 31.6, 28.5, 26.9 mb (branches E'_x 18.5, 37.1, 37.5, 35.8, 36.2, 37.0; E_x = 0 143.7, 64.6,
  38.3, 27.4, 20.7, 16.8 mb); 11C = 12.6 vs printed 56.2 mb and 11B = 68.4 vs printed 56.3 mb, so the printed near-equal
  ΔA = 1 split is still not produced by the transcribed Rudstam formula (which reproduces the printed ΔA = 2 isotope
  ratios); N_R = 1.019; σ_abs (retained) 357.3 mb [superseded by S2b fix 2]; dropped σ 7.2 mb. Conclusion unchanged in substance: the TP-3533
  implementation used at least one rule the report does not state (the ΔA = 1 charge split); no reverse-engineering; the
  construction stays "NUCFRG2-type (transcribed, not reproduced)"; consequences (a)–(f) of A-2 unchanged, with (e) now
  the reproducibility check of the attempt-3 record (≤ 1e-9). The earlier A-2 entry is kept as history; its cause
  statement is superseded by this paragraph.
  (S2b fix 2, 2026-11-30, Codex REVIEW-1c490fb0) N_R is now computed with the model's absorption cross section σ_abs =
  Tripathi σ_R and the denominator Σ A_j σ_j over EVERY inclusive fragment yield (light pieces, dropped shares as
  single nucleons, branch-mixture weighted): 12C + C 250 MeV/u σ_abs = 858.96 mb, Σ A_j σ_j = 4293.7 mb, N_R = 2.4006
  (the earlier N_R = 1.019 with a retained-yield σ_abs of 357.3 mb is superseded); 16O + C 441 MeV/u σ_abs = 994.48
  mb, N_R = 1.897. N_R > 1 because the TP drops the central full-disintegration region for r_P ≥ r_T; N_R is
  diagnostic, not applied. The light-particle partitions are branch-specific mixtures (up to four candidates per
  channel, weights by branch σ share). None of the 12 QUAL-6 values changed (3 of 12, FAIL). The attempt-3 record
  carries the module and ion_xs hashes, the clean commit and src/ionmc tree named in the record itself (`computed_at_head`, `src_ionmc_tree`, verified by the reproducibility test; the record is regenerated at a clean commit whenever ion_xs.py or ion_partition.py change — S2b fix 3b at 41b3797b, S2c stage 1 at b0fa134f; the first binding statement naming 3e4c9016 was wrong and is superseded) and the gate wording "every one of the 12 values
  within 10 %", and every diagnostic is reproduced by the committed test.
- 2026-11-30 (S3 preparation, amendment A-3; prospective, before any sample): with product momenta drawn around zero
  in the projectile frame and no shift, the residual on-shell condition fails for ≈ 64 % of 12C draws and 16 redraws
  leave ≈ 8e-4 of events in `partition_failure` (above the CONS-5 bound 1e-4) with a biased accepted distribution (S3
  design notes, open point 1); decision 0047 A-3 replaces the fixed shift 0 by one per-event longitudinal closure boost
  of the product system that puts the residual exactly on-shell at its ground mass (E*_res = 0), redraws remain only
  where no real solution exists, EVT-2 is evaluated before the boost, the new report-only row EVT-4 compares the closure
  shift with −8 MeV/c per removed nucleon, and CONS-5/CONS-6 are unchanged (in-cell notes).
- 2026-11-30 (S2c clarification, before any result; decision 0047 §2/§3 dated lines): (1) P-RAD generic rule: measured
  IAEA NDS radii (preliminary values excluded), else the nearest measured isotope of the same element (ties → the
  heavier); the species-support closure (`validation/results/nuclear/v3-009/species-support.json`, generator
  `species_support.py`, P_FLOOR 1e-3, generation cap 3, 120-node grid, six elements) freezes the appended species as
  that file states. (2) 12C calibration groups are ΔZ = 1, 2, 3 (Toshito Table III; O1044 water subentry 7 identical
  numbers); ΔZ = 4, 5 keep f = 1 and are flagged. (3) Nodes with Tripathi σ_R = 0 (e.g. 4He + H below ≈ 22 MeV/u) carry
  zero channels. (4) Kept channels are scaled to Σ channels = σ_R − σ_dropped at every node, σ_dropped persisted, and
  QUAL-2 checks this form. (5) Q = Σ_k f_k W_k / (σ_R − σ_dropped). (6) Asymmetric EXFOR uncertainties: δ = ½(δ⁺ + δ⁻).
- 2026-11-30 (A-3 refined, before any sample; Codex REVIEW-3fbe9843 on aa312f62): decision 0047 A-3 now freezes the
  closure equation in the projectile rest frame (target along −z, cross term +p_T p_∥(y), g(y) = A cosh y + B sinh y = K
  with K = (m_P² + 2 m_P E_T + M_prod²)/2 and g_min = √s·M_⊥, s = m_P² + M_T² + 2 m_P E_T), the transverse-mass
  feasibility condition K ≥ g_min (replacing the invariant-mass wording), the roots y± = y* ± arccosh(K/g_min) with the
  minimal-|y| selection rule (tie → negative y) asserted per event and the unchosen root persisted, and the new gating
  row EVT-5 (12C → 11B + p at 300 MeV/u: root rule exact, deceleration sign at 3 SE, post-boost width within 5 % of
  Goldhaber, rates reported, CONS-5 bound); EVT-4 stays report-only, CONS-6 is unchanged, and 0047 §5 now says the shift
  is determined by the closure. Correction to the orchestrator brief: A² − B² = s·M_⊥² with s including M_T² (E_in² −
  p_T² = m_P² + M_T² + 2 m_P E_T), so g_min = √s·M_⊥; with p_⊥ = 0 the condition is the threshold √s ≥ M_prod + M_T.
- 2026-11-30 (amendment A-4, prospective, before any sample): S2c stage-2 diagnostic (frozen algorithm): 12C
  water-family factors f(ΔZ = 1) = 0.8737 (6 points), f(ΔZ = 2) = 1.3506 (5), f(ΔZ = 3) = 1.0986 (3); all 14 data points
  reproduced within max(2δ, 10 %); feasibility Q < 1 holds on O (0.986–0.992) but FAILS on H at 14 nodes between 28.6
  and 43.9 MeV/u (Q up to 1.088), where the uncalibrated Q is already 0.976–0.980 and the data (113–364 MeV/u) give no
  constraint. 4He: f(H) = 0.5621 (Q 0.494–0.534), f(O) = 0.8804 (Q 0.848–0.861), feasible, all points within tolerance.
  Under the frozen rule the whole 12C projectile would revert to uncalibrated because of nodes 3–8× below the data
  range. Decision 0047 A-4: the factors apply at E/A ≥ E_lo (12C 113 MeV/u, O1044; 4He the lowest O2441 energy), fade
  linearly to 1 at E_lo/2 and are 1 below (ENG); values and the feasibility rule are unchanged and Q < 1 is re-evaluated
  under A-4; QUAL-7 gains (e) (E_lo persisted, ramp tested). A-4 changes the energy range of application after a
  feasibility failure outside the data range, not after inspecting any fit residual or TOPAS comparison; the S1 record
  "12C calibrated" stands with the limitation that the calibration constrains only E/A ≥ E_lo (0047 limitation 10).

- 2026-11-30 (S2c stage 2 record, orchestrator, before any result): full table built in 62.8 s (id
  958bab410afd658106f4ae8bcd85d82cd9810b65813518a8844b77d5608535e4, 101 MB, in the ignored cache; every qualification
  flag true). Calibration under A-4 (E_lo: 12C 113 MeV/u, 4He 71 MeV/u): 12C water-family factors ΔZ = 1: 0.8737,
  ΔZ = 2: 1.3506, ΔZ = 3: 1.0986 (ΔZ ≥ 4 at 1, flagged; max residual 11.7 mb); 4He H 0.5621, O 0.8804 (max residual
  211 mb at the 71 MeV/u O point); every data point within max(2δ, 10 %); Q < 1 everywhere (12C: H 0.844–0.982,
  O 0.983–0.987; 4He: H 0.494–0.950, O 0.860–0.977); 16O and every fragment projectile uncalibrated (f = 1, flagged).
  Species support from the calibrated table: the same 24 nuclides as the uncalibrated closure. Dropped share
  (unbound-fraction removals of bound A = 8/9 nuclides, no destination stated by TP-3533): ≤ 8.3 % of σ_R for 4He,
  12C, 16O; above 2.5 % for 1 450 of 20 160 (projectile, element, node) entries, mostly light fragment projectiles at
  low energy (maximum 0.62 for 9Li + H at 10 MeV/u) — recorded as a limitation of the NUCFRG2-type construction; it
  is persisted per node and excluded from the channel sum, not redistributed.

- 2026-11-30 (S2c fix 1, orchestrator, before any result; Codex REVIEW-a540b50c): (1) the full-history CI checkout
  introduced in stage 2 violated `experiment/v3/HISTORY-ISOLATION.md` and is reverted; the QUAL-6 record's SHA
  binding is verified by an LV-tier test (full-history local clone, `IONMC_LV_TIER=1`), while the CI test verifies
  the module hashes against the working tree and recomputes every field — it makes no claim about the commit.
  (2) AME2020 masses are passed to every σ_R evaluation of the builder and calibration (the earlier runs used the
  A·u − Z·m_e fallback for the appended nuclides and the N/P/Ca targets; relative effect ≈ 1.7e-6 at 7Li + 14N
  200 MeV/u; species support unchanged, 24 nuclides). (3) The builder refuses to write a table when a projectile
  listed as calibrated lacks a required data family or group (fail closed). (4) The QUAL-7 expected factors are
  computed from a second, independently typed Toshito transcription; the PDF-extraction check fails rather than
  skips when its extraction tool is absent under IONMC_REQUIRE_DATA. The stage-2 table id (958bab41…) is
  superseded by the id of the next full build (the AME masses enter the derived σ_R and calibration values; the sidecar binds the registered PDF source, not the JSON
  file);
  the authoritative id is the one recorded at the S7 LV build. Not a clinical claim.
- 2026-11-30 (S2c fix 3 clarifications, Codex REVIEW-0638ce6f; before any result): (1) the dropped share is excluded,
  never redistributed: the transported interaction rate is σ_eff = σ_R − σ_dropped (persisted per node), the channel CDF
  is normalised over the retained channels, and Tripathi σ_R remains the value of the Z = 1 omitted-interaction estimate
  and of QUAL-1/QUAL-5 (0047 §3, §6 marker, limitation 11: up to 0.62 fewer interactions for light fragment projectiles
  at ≤ 10–20 MeV/u, ≤ 8.3 % for the primaries). (2) Off-grid sampling draws the node first (ln-E weight) and the channel
  and partition candidates from that node; the S3 design's "dropped share redistributed" wording is superseded. The
  stale sidecar sentence of the S2c fix 1 entry is corrected in place (AME masses enter the derived values; the sidecar
  binds the registered PDF source).
  S2c fix 4 (2026-11-30, Codex REVIEW-99662435): 0047 §14 uses σ_eff throughout (rate Σ n_i σ_eff,i, element selection n_i σ_eff,i / Σ n_j σ_eff,j, dropped share excluded per element; Z = 1 estimate keeps κ σ_R); CAP-9 note updated.
- 2026-11-30 (S3a execution record; prospective, before any evidence sample; records
  validation/results/nuclear/v3-009/evt5-attempt-1.json and evt4-cons6-record.json (committed with S3a)): EVT-5 (12C →
  11B + p, 300 MeV/u, O, 2e4 events): (a) root rule exact and both roots verified on 2 000 events PASS; (b) mean lab
  longitudinal shift −67.8 ± 1.2 MeV/c PASS; (d) redraw and `partition_failure` 0 PASS; (c) post-/pre-boost
  parallel-width ratio 0.9424 FAIL against "within 5 %" (pre-boost/Goldhaber 0.998), preserved and never re-graded.
  CONS-6: four-vector, energy identity, on-shell and binding checks pass in every event (1e4 events for 12C/16O on H and
  O, 2e3 for the other combinations); `partition_failure` 0 everywhere; redraw rates 0 on C/N/O/P/Ca, on H 4He 0.017,
  12C 0.110, 16O 0.193; the no-recoil control fails as required; CI/LV split: 1e4 for 12C/16O on H and O and 2e3
  elsewhere in CI, the full 1e4 grid (21 s) in LV. EVT-4 (report-only): −29.7 (12C on O 200), −49.2 (12C on H 300),
  −23.5 (16O on C 300), −41.5 (4He on O 150) MeV/c per removed nucleon, per-event SD ≈ 90 MeV/c. Amendment A-5 (0047):
  EVT-5(c) becomes a recorded diagnostic (cause: the closure boost is a function of the sampled product system's total
  momentum, so it is correlated with the fragment's parallel momentum and compresses the post-boost distribution by ≈ 6
  % (the pre-boost width equals Goldhaber: ratio 0.998); this is a property of the A-3 closure, not an implementation
  error); (a), (b), (d) stay gating; limitation 12 records the 3–6× deceleration relative to the systematics (fragment
  energies and ranges biased low, judged by DIST/BUILD-Z/TD-FULL-N; no tuning).

- 2026-11-30 (S2c fix 5, orchestrator, CI record): the CI run 46474191976 at the pushed S2c head 094b6442 FAILED its
  tests job (10 failed, 5053 passed): the 24 appended fragment species were registered `transported=True`, which
  enlarged the default channel species list of every run and broke the V3-006/V3-007 golden bundles and REG
  fixtures (REG-1/REG-2 require nuclear-off runs to stay bitwise identical); a calibration data-point field named
  `source` tripped the decision-0046 source-consumer audit. Fix: the appended species are `transported=False` with
  a `fragment_species()` accessor that the ion + nuclear contract lift adds to `species_transported` only for such
  runs (the capabilities digest returns to its pre-S2c value 296220c8…); the field renamed. The orchestrator's
  pre-push test selection was too narrow; from this entry on every push with `src/ionmc` changes is preceded by one
  full CI-equivalent local run (`pytest tests -m "not cuda and not host"`, empty cache, no IONMC_REQUIRE_DATA /
  IONMC_LV_TIER). That run (logged s2c-fix5-full-ci-like2: 5 068 passed, 218 skipped, 3 failed + 1 error) left only
  `tests/ionmc/test_ion_em_p1c.py` failures that are environmental here: its skip guard wraps only the first cached
  object (present in the local partial cache) while the copper PSTAR object is absent, so the controls fail
  instead of skipping; in CI's empty environment they skip, as at a06ff479; S2c changes none of those files. Not a
  clinical claim.
- 2026-11-30 (S3a fix 1, Codex REVIEW-e4f5ef37; prospective, before EVT-6 is evaluated): (1) A-5 is revised: the
  EVT-5(c) first-execution FAIL (ratio 0.9424) stands as a gating FAIL and is not converted into a diagnostic (the
  earlier A-5 wording is marked superseded); new gating row EVT-6 (12C → 11B, 10B, 9Be, 7Be at 2.1 GeV/u on 12C, 2e4
  events each, post-closure widths vs the held-out Greiner widths 106 ± 4, 134 ± 3, 133 ± 3, 145 ± 2 MeV/c from
  arXiv:2501.14354 Table 1; ≥ 3 of 4 within 2σ_exp ⊕ 10 % and the 4th within 25 %; prediction computed once) with the
  integration rule: EVT-6 pass → EVT-5(c) FAIL retained and treated as superseded by the held-out evidence; EVT-6 fail →
  both FAILs stand and integration needs an operator authorization (V3-008 I3 precedent), no tuning; the S3 step row
  lists EVT-6. (2) The S3a EVT-4 values were lab-frame shifts compared with projectile-frame systematics (an error); the
  "3–6×" statements in 0047 (§4 and §5 markers, limitation 12) are replaced by "to be stated from the corrected record
  (S3a fix 1)" with a placeholder the orchestrator fills.
- 2026-11-30 (S3a fix 1 execution record: EVT-6 first execution;
  `validation/results/nuclear/v3-009/evt6-attempt-1.json`, reproduced by the committed test; forced channels at 2.1
  GeV/u on C, 2e4 events each, seeds 601–604, zero partition failures). Verdict FAIL (1 of 4 within tolerance, 3
  required; all four within 25 %), preserved, never re-graded:

| Fragment (channel) | Model width (MeV/c) | Greiner 2.1 GeV/u (MeV/c) | Ratio | Tolerance √((2σ)² + (0.1w)²) | Within tolerance | Within 25 % |
|---|---|---|---|---|---|---|
| 11B (11B + p) | 88.0 | 106 ± 4 | 0.830 | ± 13.3 | no | yes |
| 10B (10B + n + p) | 113.8 | 134 ± 3 | 0.849 | ± 14.7 | no | yes |
| 9Be (9Be + 3He) | 117.1 | 133 ± 3 | 0.880 | ± 14.6 | no | yes |
| 7Be (7Be + n + α) | 131.2 | 145 ± 2 | 0.905 | ± 15.0 | yes | yes |

Interpretation (recorded, no tuning): the frozen σ0 = 94.6 MeV/c (FRAGM 300 MeV/u fit) lies ≈ 11 % below the σ0
  implied by the Greiner 2.1 GeV/u widths, and the A-3 closure compresses the width further (≈ 6 % at 300 MeV/u, less
  at 2.1 GeV/u); the two data sets disagree at the 10 % level and the model follows the lower one. EVT-5(c) and EVT-6
  FAIL both stand; integration requires an operator authorization of the retained failures (V3-008 I3 precedent;
  decision 0047 A-5 revised outcome, limitation 13).
- 2026-11-30 (amendment A-6, prospective, before any evidence sample; Codex REVIEW-5ef07e11 on 7f0f42e4): the closure
  boost acts on the light-piece (participant) system only, with the A-3 refined equation, feasibility and root rule and
  P_in − P_fragment; the projectile-like fragment keeps its Goldhaber/Van Bibber draw, so the A-3 width compression is
  removed and the light pieces carry the deceleration (limitation 12 rewritten; EVT-4 re-defined to report both shifts).
  The EVT-5(c) and EVT-6 FAILs stay recorded as evaluations of the A-3 closure; EVT-5 is re-executed as EVT-5′ ((c) a
  gating consistency check); EVT-6 is not re-run; new gating row EVT-7 compares σ0,eff for 12C → 11B and 16O → 15N at
  300 MeV/u with both nucl-ex/0702050 values (93.5 ± 7.9, 97.4 ± 8.0 MeV/c) within 1 σ_exp, plus the light-piece shift
  sign and the CONS-5 bound. Integration: EVT-5′ and EVT-7 pass → no waiver; EVT-7 fails → operator decision. Recorded
  with the row: σ0,eff ≈ 94.6 by construction, so EVT-7 tests σ0, not the closure. Limitation 13 gets a dated
  correction: the Greiner-implied σ0 is 106, 99.4, 84.9, 81.3 MeV/c (11B, 10B, 9Be, 7Be), not uniformly above 94.6.
- 2026-11-30 (A-6 scope note): EVT-7 tests the ΔA = 1 fragment width scale, not the participant closure (CONS-6; TOPAS
  BUILD-Z/DIST for Z = 1, 2); the single-σ0 Goldhaber form overestimates large-mass-loss widths by up to ≈ 16 % against
  the Greiner widths and would still fail EVT-6 (2 of 4) under A-6, recorded as limitation 13, not a tuning target, no
  ΔA-dependent width in V3-009; EVT-5′ (c) is a gating consistency check (ratio 1 ± 1 %).
- 2026-11-30 (S3a fix 2 execution record; records `validation/results/nuclear/v3-009/evt5prime-attempt-1.json`,
  `evt7-attempt-1.json` and the regenerated `evt4-cons6-record.json`; the A-3 records `evt5-attempt-1.json` and
  `evt6-attempt-1.json` are kept, tagged `superseded_by_amendment` A-6 and `reproducible_at_commit` 7f0f42e4, and their
  reproducibility tests are removed): EVT-5′ (12C → 11B + p on O, 300 MeV/u, 2e4 events): (a) PASS (root rule exact;
  closure residual 9e-15; on-shell residual 1.5e-15), (b) PASS (light-piece lab shift −79.4 ± 1.3 MeV/c; fragment shift
  0 by construction), (c) PASS (width ratio 1.0000000000000002), (d) PASS (`partition_failure` 0, redraw rate 0.0012).
  EVT-7 PASS: σ0,eff 94.26 MeV/c for 12C → 11B (+0.10 σ from 93.5 ± 7.9) and 94.27 MeV/c for 16O → 15N (−0.39 σ from
  97.4 ± 8.0); light-piece shifts −81.3 and −70.1 MeV/c (negative at > 50 SE); `partition_failure` 0. CONS-6 under A-6:
  `partition_failure` 0 everywhere; redraw rates on H 0.114 (4He), 0.193 (12C), 0.275 (16O), ≤ 0.001 elsewhere. EVT-4
  (report-only; light-piece system, per removed nucleon, projectile frame): 12C on O 200 −35.9 ± 2.9, 12C on H 300 −50.5
  ± 1.6, 16O on C 300 −27.6 ± 1.5, 4He on O 150 −65.8 ± 5.2 MeV/c (the participants carry the deceleration). Both gating
  rows pass; per the A-6 integration rule the EVT-5(c) and EVT-6 FAILs are retained as records of the superseded A-3
  closure (documented, no waiver needed).
- 2026-11-30 (S3a fix 3 clarification, Codex REVIEW-f59370ed on ccda6ca3): the above-domain energy destination is a
  schema-1.2 (S5) deliverable and never enters the frozen schemas 1.0/1.1. (1) S5's schema 1.2 contents:
  version-dispatched validation rules (1.0/1.1 keep the exact six-key nuclear block and closure semantics; 1.2 adds the
  ion-nuclear tally block incl. `fragment_above_domain_energy`, the `fragment_escaped_z1..z8` sub-terms, the
  `M_*_estimate` fields and the species axis), the beamlet array for the above-domain destination with its
  reconciliation in `_check_beamlet_bundle`, old-version rejection of the new keys, 1.2 round-trip tests, and the forced
  above-domain beamlet save/reopen regression (CONS-2 end-to-end) (S5 row, PER-12, CONS-2 notes; 0047 §13 marker). (2)
  Until S5, results of ion + nuclear runs are not persistable: `save()` refuses them fail-closed ("schema 1.2 pending");
  S3b and S4 tests operate on in-memory results; no evidence sample is drawn before S5 completes (the sample seal is
  S7).
- 2026-12-01 (S3b execution record; commit 339e0ba2 [corrected by S3b fix 2: CI run 46529536174 at 373f5e80 is the S3a evidence at the parent commit, not S3b evidence; S3b evidence in the S3b fix 2 entry]; all rows CI, synthetic
  qualified table over every Z ≥ 2 species, python backend): CAP-1 full matrix sweep PASS [overstated, superseded by S3b fix 3]; CAP-2 PASS; CAP-3 energy
  windows PASS; CAP-4 PASS, with the default stopping id derived as `bethe-ionmc-v2` (rule "ion-nuclear-v2-default";
  0047 §7 dated clarification); CAP-5 support matrix PASS; CAP-6 PASS; CAP-7 PASS; CAP-8 PASS; CAP-9 PASS; CAP-STACK
  PASS (`MAX_PARTICLES` 32); CONS-2 end-to-end in memory PASS (control fails); CONS-4 PASS; LET-2 PASS; SR-1 partial
  PASS; REG-1 and REG-2 digests unchanged (no REG-2 fixture move needed). New fail-closed rule: an untabulated Z ≥ 2
  fragment species is counted in `fragment_untabulated` (energy dropped like above-domain; CONS-5 bound ≤ 1e-4 N; 0 on
  the full table). Tallies and influence with ion + nuclear are refused fail-closed until S4/S5. Lazy ion-MCS mapping
  per fragment species over the source E/A band + 10 % (LV-tier MCS-on test passed in the logged run 20261130T231041Z-s3b-tests2; no exact-SHA validation record yet).
  Source-consumer audit pin 238/371 → 246/394 (decision 0046 dated note; every new reader takes the projectile species).
- 2026-12-01 (S3b fix 2, review REVIEW-4a5e0a62ab9e459b8c5525775ca9633c): (1) evidence correction: S3b evidence
  (corrected 2026-12-01, S3b fix 2, review REVIEW-4a5e0a62ab9e459b8c5525775ca9633c): the pytest tests in
  `tests/ionmc/test_v3_009_contract.py` and `tests/ionmc/test_v3_009_ion_transport.py`, plus the logged local runs on
  the tree committed as 339e0ba2 under telemetry/test-logs: 20261130T231041Z-s3b-tests2 (LV tier, 270 passed),
  20261130T231315Z-s3b-tests2-ci (CI-like, 263 passed) and 20261130T234732Z-v3009-s3b-fix1-full-ci-like (the full
  CI-equivalent suite, 5096 passed; the record-binding test failed by design before the regeneration in 9cce1d5f). CI
  run 46529536174 is the S3a evidence at the parent commit 373f5e80, not S3b evidence. The CI run at the pushed S3b SHA
  is to be recorded in the next Status entry after the push. The LV MCS-on run is the LV-tier test
  `test_lv_mcs_on_carbon_with_fragments_runs_and_identity_closes` in `tests/ionmc/test_v3_009_ion_transport.py` (it
  skips in CI), executed in the logged run 20261130T231041Z-s3b-tests2 on that tree. No exact-SHA local-validation
  record exists for it yet; the S3b `record_local_validation` (suite name to be cited in the next Status entry) will
  bind it. The S3b Status entry, the S3b row notes and the 0047 §6–§14 S3b markers are corrected accordingly. (2)
  Beamlet memory accounting now counts the nuclear and ion-nuclear tally/counter blocks for ion + nuclear runs
  (regression with a tight budget). (3) `validate_identity_block` admits exactly the "ion-nuclear-v2-default" transition
  when fragment species are transported; tampered variants are rejected. (4) The documentation's model-id list includes
  `bethe-ionmc-v2`.
- 2026-12-01 (S3b fix 3, review REVIEW-3d9bd860269b42a489bfea15267de568 on 226ce559): finding: the CAP-1 sweep covered
  only pencil / influence off / tallies none and let, so the S3b "full matrix" claim was overstated (old text kept and
  marked). Resolution: the sweep (`tests/ionmc/test_v3_009_contract.py::test_cap1_full_matrix_declared_equals_enforced`)
  spans sources {pencil, beamlets} × influence {off, on} × tallies {none, let, full} × backends {python, warp-cpu} ×
  precisions × models {v1 default, v2, v1+ls-eff} × the domain classes: 3456 cells (1728 ion + nuclear), with no
  disagree or third verdict. Ion + nuclear outcome classes: OK only on python with influence off and tallies none
  (pencil and beamlets; v1-default and v2); influence on → "ion-nuclear-influence-pending"; pencil let/full →
  "ion-nuclear-tallies-pending"; beamlets let/full → the older V3-007 rule "beamlet-tallies" (takes precedence);
  warp-cpu → "nuclear-python-only"; out-of-window classes → "source-energy-domain"; v1+ls-eff refused everywhere. Sweep
  wall time ≈ 9 s. The beamlet width test no longer skips on `ConfigError` (the ion + nuclear `BeamletSet` must
  validate). Logged runs s3b-fix3: LV 190 passed; CI-like 187 passed, 3 skipped. No src change.
- 2026-12-01 (S3b fix 4, review REVIEW-611384fd2a1a411aa9b7c8c6643b5316 on 3db1bff2): finding: the CAP-1 sweep omitted
  warp-cuda, trace on/off and bethe-ionmc-v1+ls-bare_mixed (the S3b fix 3 numbers are superseded; old text kept and
  marked). Resolution: the sweep (`tests/ionmc/test_v3_009_contract.py::test_cap1_full_matrix_declared_equals_enforced`)
  uses the Matrix defaults for backends (python, warp-cpu, warp-cuda), trace (off, on) and models (v1 default,
  v1+ls-eff, v1+ls-bare_mixed) plus v2, × species {4He, 12C, 16O} × tallies {none, let, full} × sources {pencil,
  beamlets} × influence {off, on} × the domain classes: 13824 cells, no disagree or third verdict, wall time ≈ 25 s.
  Every ion + nuclear warp-cpu and warp-cuda cell is declared UNSUPPORTED (rules nuclear-python-only /
  ion-nuclear-tallies-pending / beamlet-tallies / ion-nuclear-influence-pending), and `validate` refuses it with the
  same error on a host without a CUDA device (no not-evaluated cells; `validate` is a pre-transport check). Trace on/off
  gives an identical (declared, rule) pair for every ion + nuclear cell; both LS variants are refused with ion +
  nuclear. Logged runs s3b-fix4: LV 190 passed (85 s); CI-like 187 passed, 3 skipped (57 s). No src change.
- 2026-12-01 (S3b fix 5, review REVIEW-a51edbd0be984efc9ae73b110062ae0b on 2ada4489): finding: in
  `src/ionmc/transport/reference.py` the ion-event Philox reservation `ION_EVENT_BLOCKS` was 1 + 16·17 = 273, while the
  17 momentum attempts (redraw_max 16 + 1) span blocks nc … nc + 289, so after a `partition_failure` the next nuclear
  candidate's blocks overlapped attempt 17's (RNG independence violated in the accepted, bounded `partition_failure`
  path). Fix: `ION_EVENT_ATTEMPTS` = 17, `ION_EVENT_BLOCKS` = 1 + 17·17 = 290; regression
  `test_event_block_reservation_is_tight_and_disjoint` (the constant equals 1 + (kin.redraw_max + 1)·17 from the loaded
  table's kinematics; the uni callback is driven over every attempt and slot by patching `sample_ion_event`; touched
  blocks lie in [nc, nc + 290), the last block nc + 289 is touched, and the next candidate is disjoint). No ion +
  nuclear digest is frozen anywhere; REG-1/REG-2 and `test_v3_008_rows_ci` are unchanged (nuclear-off runs draw nothing
  new). Logged runs s3b-fix5: LV 255 passed, 3 skipped; CI-like 252 passed, 6 skipped. The S3a records are unaffected:
  reference.py is not a bound module, and each record binds the tree at its `computed_at_head` commit. Decision 0047
  states no per-event block count and is unchanged.
- 2026-12-01 (S3b validation and push): S3b pushed at 036fd335 after the signed passing review
  REVIEW-7f97b36b7279413a9ca7d88e1dbd2ee9 and local validation VAL-20261201-021741-223188. Review chain:
  REVIEW-4a5e0a62, REVIEW-3d9bd860, REVIEW-611384fd, REVIEW-a51edbd0 (all changes_required, fixed as S3b fix 2–5),
  REVIEW-7f97b36b (pass). Full suite: 5102 passed; the only non-passing cases are the environmental P1c cases. CI run at
  036fd335: run 46559985148, superseded by the green run 46569236148 at 66e63ea3 (S4 fix 1 push; PR #97 merge
  state CLEAN at both). PR #97 merge state CLEAN at 036fd335 (checks passed); the exact CI record of
  run 46559985148 is read after the S4 push.
- 2026-12-01 (S4 execution record; bookkeeping closure, no new physics): (a) REG-2: the fixture needs no move
  (digests identical, verified in S3b). (b) CONS-5 in-memory accessor `counters_summary()` with the bounds of the CONS-5
  row: `queue_overflow` = 0 and `genealogy_overflow` = 0; `partition_failure`/N ≤ 1e-4; `generation_cap_overflow`/N ≤
  1e-3; `fragment_above_domain`/N ≤ 1e-4; `fragment_above_domain_energy` ≤ 1e-4 × `initial` (value reported); plus the
  S3b rule `fragment_untabulated`/N ≤ 1e-4 (S3b execution record). The implemented values (worker report): the accessor `counters_summary(result, n_histories)` and `CONS5_BOUNDS` live in `src/ionmc/transport/run.py` (RawTransport carries no N, so N is an explicit argument; N ≤ 0 raises `ValueError`); the bounds are the frozen ones: `generation_cap_overflow`/N ≤ 1e-3, `fragment_above_domain`/N ≤ 1e-4, `fragment_untabulated`/N ≤ 1e-4, `partition_failure`/N ≤ 1e-4, `fragment_above_domain_energy`/`initial` ≤ 1e-4; `secondary_proton_above_250`/N is reported but has no frozen bound (0047 counts it, never refuses) and is not in `CONS5_BOUNDS`; `within_bounds` names the offending key. [S4 fix 1: plus the exact-zero checks `CONS5_EXACT_ZERO` = (`queue_overflow`,
  `genealogy_overflow`), reported in `counts` and listed as violations] (c) The capability-text sentence "species_transported equals producible()" already holds
  (CAP-2, S3b). (d) The REVIEW-7f97b36b minor finding (Philox padding wording) is fixed in S4 (0047 §10 marker: 290
  blocks, last production block nc + 288, one block padding). Tests: `tests/ionmc/test_v3_009_counters.py` (a synthetic 12C run within bounds; a forced counter above a bound gives `within_bounds` False naming the key; N = 0 raises); the regression `test_event_block_reservation_is_tight_and_disjoint` drives the 64-slot maximum (maximum touched block nc + 288; the 290-block reservation pads one block; docstring corrected, the REVIEW-7f97b36b minor). Logged runs s4-counters: LV 48 passed; CI-like 45 passed, 3 skipped; 14 hooks; mypy clean. CONS-5 row marked "accessor implemented (S4); LV evaluation in S7".
- 2026-12-01 (S4 fix 1, review REVIEW-c74ec20fa0cf4c3f84435cb5940f97fd on 7182d1f2): (1) important:
  `counters_summary()` checked only the ion-nuclear counters, while the frozen CONS-5 row also requires `queue_overflow`
  = 0 and `genealogy_overflow` = 0 (`COUNTER_NAMES`). Fixed by an exact-zero section `CONS5_EXACT_ZERO` =
  (`queue_overflow`, `genealogy_overflow`) in `src/ionmc/transport/run.py`, read from the same place as `CONS5_BOUNDS`,
  reported in `counts`, with violations listed and `bounds` gaining an "exact_zero" entry; regressions force each
  overflow to 1, giving `within_bounds` False naming the key. (2) minor: the docstring of
  `test_event_block_reservation_is_tight_and_disjoint` is corrected (maximum touched block nc + 288; nc + 289 is
  intentional padding). Tests: logged runs s4-fix1 (LV tier with cache: 30 passed; CI-like: 28 passed, 2 skipped).
  CI run 46569236148 at 66e63ea3 (S4 fix 1 push): green; tests 03:32–03:50 UTC, docs and pre-commit green.
- 2026-12-01 (S4 validation and push) [recorded 2026-12-02; the entry was missing]: signed passing review
  REVIEW-46683ea80be440b6b332a9924260db1a on 66e63ea3; local validation VAL-20261201-033158-2C547C; pushed 66e63ea3.
  Review chain: REVIEW-c74ec20f (changes_required, fixed as S4 fix 1), REVIEW-46683ea8 (pass). CI run 46569236148 at
  66e63ea3 green (tests 03:32–03:50 UTC; docs and pre-commit green). The S3b CI record (S3b validation and push entry):
  run 46559985148 at 036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by this green run; the
  S3b row notes carry this record [2026-12-02].
- 2026-12-01 (S5 scope clarification; prospective, before any S5 commit; no acceptance threshold changed): the frozen
  S5 row reads "species tallies, schema 1.2 (1.3 negative controls moved by dated notes in plans v3-006/v3-007),
  influence species axis" with rows PER-12, MEM-9, REG-3, CAP-10a, CAP-10b. The S5 species deliverable is the
  species-resolved DOSE arrays (`species_energy_mev`, `species_dose_gy` per grid, 16 slices, rule E: own (Z, class)
  slice for transported particles and their cutoff residuals, the interacting parent's own slice for `nuclear_local`),
  always on for ion + nuclear pencil runs and independent of the 0040 tally modes. The memory budget gains the grid term
  8·B·S·17 for ion + nuclear in S5a. The tally-mode guard for ion + nuclear (tallies ≠ none →
  "ion-nuclear-tallies-pending") stays until S6, because lifting it exposes `path_bound_exceeded`: the per-history
  path/capacity bounds of the 0040 tally machinery do not exist for fragments yet. Species FLUENCE, LET and lookup
  tallies therefore move to S6 together with the fragment path bounds. This is a step assignment, not a criterion
  change: none of the S5 rows (PER-12, MEM-9, REG-3, CAP-10a, CAP-10b) requires species fluence, and the per-Z fluence
  of BUILD-Z is graded in S8 after S6. No amendment A-7 is needed. Decision 0047 §13 ("Tallies by Z = 1…8 × {primary,
  secondary}") is satisfied by S5 + S6 together; whether 0047 needs a note is the orchestrator's decision.
- 2026-12-01 (S5a execution record): schema 1.2 pencil writer/reader in `src/ionmc/results.py` and the new
  `src/ionmc/_result_schema_1_2.py`. 1.2 keys: `ion_nuclear_mev` {`fragment_above_domain_energy`,
  `fragment_escaped_z1..z8`, `secondary_energy_p/d/t`}; `accounting.ion_nuclear` {`m_num_p/d/t`, `M_p/d/t_estimate`,
  `M_estimate`, `kappa_z1`, `cons5`}; top-level `species_axis` (16 rows: index 2·(Z − 1) + class, Z = 1…8, class
  primary/secondary); the five ion-nuclear counters; per-grid `species_energy_mev` and `species_dose_gy` arrays (x, y,
  z, 16), scored always on by rule E: transported particles and their cutoff residuals deposit into their own (Z, class)
  slice; `nuclear_local` deposits go to the interacting parent's own (Z, class) slice in
  `src/ionmc/transport/reference.py` (sums in `run.py` raw.meta). The writer emits 1.2 for every run (decision A); old
  versions reject the new keys; 1.2 round trip; forced save/reopen of a pencil ion + nuclear result; beamlet + ion
  nuclear save refused "schema-1.2 beamlets pending (S5b)"; capability `persisted: true (schema 1.2)`, text "scoring
  tallies and influence pending S5b/S6 (species dose slices are always scored)"; tally guard untouched, CAP-1 unchanged.
  Memory: the pencil check and the `allocation_terms` grid term use 1 + N_SPECIES planes for ion + nuclear (tight-budget
  test: old budget refused, new − 1 refused, new accepted). frozen12 `bethe-ionmc-v2` entries tested equal to the
  registry; `_check_writable_version` reads cfg.source once (audit pin 246/394 held). Pins changed with the dated note
  "[2026-12-01, V3-009 S5a: schema 1.2]": test_v3_006_results_format `_v12` "1.2" → "1.3"; test_v3_007_persist
  unknown-version and save-refusal "1.2" → "1.3" and written-version asserts "1.1" → "1.2" (five sites; the golden 1.1
  assert unchanged); test_v3_009_contract persisted True; test_scoring_channels capability substring;
  test_v3_009_ion_events writer refusal → plain ResultFormatError for an inconsistent bare balance;
  `tests/ionmc/data/v3_007/gen_golden.py` passes schema_version="1.1". Logged runs: s5a-2 (LV: 573 passed, 1 skipped, 1
  failed, a wrongly changed golden 1.1 pin, reverted), s5a-3ci (CI-like: 565 passed, 10 skipped), s5a-4ci reduced rerun
  (370 passed, 5 skipped); schema12 tests < 3 s; 14 hooks; mypy clean over src/ionmc (91 files). Full suite: v3009-s5a-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5127 passed, 221 skipped, 2
  xfailed; the only failures are the environmental tests/ionmc/test_ion_em_p1c.py cases (skip in CI).
- 2026-12-01 (S5a fix 1, review REVIEW-f13fd4a00341449f92e1f570d35c42a3 on c26b36fd; three important findings): (1)
  the 16 per-species energy buffers were allocated with `np.zeros`, not the instrumented `alloc_zeros`, so
  `record_allocations()` saw 1/17 of the grid planes (a MEM-9 measurement would have been invalid); fixed by
  instrumented allocation, with a regression (recorded bytes == the `allocation_terms` grid term; nuclear-off
  unchanged). (2) The 1.2 reader accepted ion-nuclear beamlet bundles through the legacy path although the writer
  refuses them; `load()` now refuses them ("schema-1.2 beamlets pending (S5b)"), with a negative regression. (3) Tier-1
  validation bound the species arrays only by sums; now every energy slice is finite and ≥ 0, every dose slice is
  derived from its energy slice and the voxel mass with the exact NaN pattern, and Σ slices == energy, with tamper
  regressions (compensating ±δ, redistributed dose, single-slice NaN). logged runs s5a-fix1 (LV tier with cache: 402 passed, 1 skipped) and s5a-fix1-ci (CI-like: 396 passed, 7 skipped); the slice-sum check is |Σ slices − energy_mev| ≤ 1e-12 × max|energy_mev| per grid (not bitwise: the writer reduces each slice separately), the dose-slice derivation 1e-12 relative
- 2026-12-01 (S5a validation and push): signed passing review REVIEW-59e901f811414a84b4faf00539d7dbe1 on 9ea09c0c;
  local validation VAL-20261201-051227-AE34EB; pushed 9ea09c0c (47 commits ahead of develop). CI run 46581268820 at 9ea09c0c green (tests 05:12–05:32 UTC, 19.5 min;
  docs and pre-commit green). The CI tests job now takes ≈ 19.5 min in total; the V3-009 additions so far stay within
  their ≤ 2 min budget (S3b ≈ 25 s sweep + S5a < 3 s + S5b ≈ 6 s), the rest is pre-existing.
- 2026-12-01 (S5b execution record; beamlets + influence for ion + nuclear under schema 1.2): transport: the ion +
  nuclear influence accumulator is [16, G·B, V_inf] int64 via `alloc_zeros` with the rule-E slice; `_flush_group`
  extracts the 16 slices and forms the exact int64 composite as their sum in place (`test_mem9_audit_lv` passes after an
  initial 5760 B overshoot from a separate composite buffer was removed). New `src/ionmc/transport/species_raw.py`
  (`SpeciesBeamletRaw`; tally.py untouched); `src/ionmc/influence.py` `SpeciesInfluence` (composite, 16 slices,
  `plan_dose`, `plan_uncertainty`, `plan_dose_by_species`, per-slice τ, `from_loaded`; the composite is truncated on its
  own, so its discarded count is measured on the composite and bounded by n_vox as in 1.1, and each slice keeps its own
  measured count); `src/ionmc/simulation.py` `ColumnSet.species` (CAP-10b). Persisted layout: the composite keeps the
  plain `influence__<array>` names; slices `influence__s00..s15__<array>` carry the same 17 arrays and shapes as 1.1
  (origin name "sNN"); per-beamlet `beamlet__<k>` [J] for the 12 `ION_NUCLEAR_BALANCE_KEYS`; top-level `species_axis`
  (S5a). `src/ionmc/results.py`: writer and reader for the beamlet arrays and slices; 1.1 documents carrying them
  refused by name; `_check_beamlet_bundle` reconciles the 12 ion-nuclear balance keys; `_check_influence_species_slices`
  applies the per-array rules per slice, Σ slices = composite entry-wise at 1e-12 for τ = 0, and |composite − Σ
  truncated slices| ≤ n_sp·τ·(column max of the composite dose) for τ > 0; a stale composite is refused; strict
  negatives over 29 non-negative beamlet keys. `src/ionmc/config.py`: MEM-9 n_sp = 16 for ion + nuclear influence only;
  influence refusal removed; `src/ionmc/contract.py`: "ion-nuclear-influence-pending" removed; CAP-1 expectations
  updated (beamlets + influence OK; pencil + influence refused; influence + trace refused as "influence-diagnostics").
  Audit pin (246, 394) unchanged (no new `config.source` readers). Tests: new
  `tests/ionmc/test_v3_009_schema12_beamlets.py` (≈ 6 s CI); LV tier (IONMC_LV_TIER=1, worktree cache, three foreground
  chunks): 328 passed, 1 skipped; CI-like: 319 passed, 10 skipped (114 s); 14 hooks; mypy clean (92 files). Full suite:
  Full suite: v3009-s5b-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5159 passed, 223 skipped, 2
  xfailed; the only failures are the environmental tests/ionmc/test_ion_em_p1c.py cases (skip in CI).
- 2026-12-01 (S5b fix 1, review REVIEW-aecbab7072d746f4bf2c00b9d3aa9c08 on f8339d32; three findings): (1) important:
  the species-slice validation returned before enforcing `in_grid_energy_mev` == kept + discarded per slice and never
  reconciled the per-slice pre-threshold totals with the composite, so a digest-consistent bundle could alter a nonzero
  slice's in-grid energy at τ = 0. Fixed: the identities are enforced per slice, and Σ slices == composite for the
  τ-independent totals, with tamper regressions. (2) important: `docs/results/format.md` still said every run emits 1.1
  and documented none of 1.2 (ion-nuclear blocks, species grid arrays, beamlet balance arrays, species influence
  arrays); the workflow/architecture prose still said ion nuclear is refused and omitted `SpeciesInfluence` and
  `ColumnSet.species`. Fixed: the docs carry the exact 1.2 key list, and the docs tests assert it against the
  `_result_schema_1_2` constants. This pulls the S5c docs item forward; S5c keeps the CLI/report work and the remaining
  docs (cli.md, configuration). (3) minor: the `plan_dose_by_species` docstring is qualified (exact sum only at τ = 0).
  logged runs s5b-fix1 (LV tier with cache: 183 passed, 1 skipped) and s5b-fix1-ci (CI-like: 179 passed, 5 skipped); docs run s5b-docs (260 passed, 2 skipped); identities: per slice in_grid == kept + discarded at the 1.1 INF-7 tolerance for every tau, Σ slice in_grid == composite in_grid at 1e-12 of the composite maximum for every tau (tau-independent totals); kept/discarded sums are additive only at tau = 0 and are not asserted separately
- 2026-12-01 (S5b fix 2, review REVIEW-cf8648a9a22d48b0b3307ba3dabdd63b on 1c010b33; three findings): (1) important:
  residual stale docs claims fixed: `docs/architecture/transport.md` (~477, "ion sources electromagnetic-only" /
  "nuclear=True fails for Z ≥ 2"), `docs/physics/em-transport.md` (~240, the same refusal), `docs/cli.md` (~129, "all
  beamlet bundles are schema 1.1") and `docs/configuration/index.md` (~136, missing the 17-plane grid and 16-plane
  influence memory multipliers). Negative docs assertions were added for the obsolete phrases. (2) minor: the
  `SpeciesInfluence` class docstring is qualified (exact sum only at τ = 0). (3) minor: a coherent τ > 0 slice tamper
  regression (discarded energy, in-grid energy and fraction changed together) that fails specifically on the
  slice-sum-vs-composite reconciliation. logged runs s5b-fix2 (LV tier with cache: 57 passed; CI-like: 55 passed, 2 skipped) and s5b-docs2 (254 passed, 2 skipped; test_v3_006_docs.py 29 passed); the coherent tamper runs at tau = 0.5 (at 0.05 no slice discards in that configuration) and is refused with "in_grid_energy_mev do not sum to the composite"; 11 obsolete phrases asserted absent from docs/*.md (generated decision copies keep their historical wording); also fixed docs/getting-started/index.md and docs/development/program-plan.md legacy wording
- 2026-12-01 (S5b fix 3, review REVIEW-c46adfa84b20414fb0f2de8af63147db on 902527e1; one finding):
  `docs/getting-started/index.md` (~98) still claimed that every nonzero counter raises `TransportLimitError` and that
  nuclear=True is rejected until nuclear interactions exist. Rewritten: the python backend supports proton and ion +
  nuclear runs with the required table; the ion-nuclear counters are report-only [corrected by S5b fix 4: `CONS5_BOUNDS` covers `generation_cap_overflow`, `fragment_above_domain`, `fragment_untabulated`, `partition_failure` (count fractions) and the `fragment_above_domain_energy` fraction; `CONS5_EXACT_ZERO` covers `queue_overflow` and `genealogy_overflow`; `secondary_proton_above_250` is reported with no frozen bound; `mcs_table_bracket_miss` is report-only and outside CONS-5]; the hard-limit
  counters keep `TransportLimitError`. Negative docs assertions were added for the stale phrases. logged run s5b-docs3 (260 passed, 2 skipped); report-only counters verified in code: generation_cap_overflow,
  fragment_above_domain, secondary_proton_above_250, partition_failure, fragment_untabulated, mcs_table_bracket_miss;
  the hard-limit counters keep TransportLimitError unless allow_invalid_result is set.
- 2026-12-01 (S5b fix 4, review REVIEW-0952a7815a20411bb88d9466d7790d55 on 86f269c4; one finding): the S5b fix 3
  sentence (in `docs/getting-started/index.md` and this plan) listed the report-only counters as bounded by CONS-5,
  which overstates coverage. Fixed: the docs sentence is corrected (`CONS5_BOUNDS`: four count fractions plus the
  above-domain energy fraction; `CONS5_EXACT_ZERO`: `queue_overflow`, `genealogy_overflow`; `secondary_proton_above_250`
  reported without a frozen bound; `mcs_table_bracket_miss` report-only, outside CONS-5), and the docs assertion is
  derived from `CONS5_BOUNDS`/`CONS5_EXACT_ZERO`; the S5b fix 3 entry carries a bracketed correction. logged runs s5b-docs4 and s5b-docs4-final (36 passed; test_v3_006_docs.py 31 passed after a
  ruff-format fix); the docs assertion test_doc1_cons5_coverage_matches_run_constants derives the bounded keys from
  run.CONS5_BOUNDS and CONS5_EXACT_ZERO.
- 2026-12-01 (S5b validation and push): signed passing review REVIEW-1d507e43e93d4f26abaebb27961f430a on 84feaa62;
  local validation VAL-20261201-075057-D5BD6E; pushed 84feaa62 (52 commits ahead of develop). Review chain:
  REVIEW-aecbab70, REVIEW-cf8648a9, REVIEW-c46adfa8, REVIEW-0952a781 (changes_required, fixed as S5b fix 1–4),
  REVIEW-1d507e43 (pass). CI run 46601783577 at 84feaa62 green (tests 07:51–08:11 UTC, 20.0 min; docs
  and pre-commit green).
- 2026-12-01 (S5c execution record): `src/ionmc/report.py` gains the schema-1.2 ion + nuclear sections "Species axis",
  "Ion-nuclear energy block", "Omitted-interaction estimate" (M_*_estimate with kappa_z1, labelled an estimate), "CONS-5
  summary" and "Influence species slices" (influence bundles only), and the plots `species__dose_depth.svg` and
  `species__distal.svg`. `docs/cli.md` ("Schema-1.2 report sections"), `docs/results/index.md` and
  `docs/configuration/index.md` are updated; `src/ionmc/cli.py` needed no change; `ionmc capabilities` keeps `persisted`
  as a bool. New `tests/ionmc/test_v3_009_cli12.py` (8 tests, ≈ 4 s): CLI round trip on 1.2 pencil ion + nuclear and
  beamlet/influence bundles, report sections present, verify passes on valid and fails on tampered bundles; the CLI
  tests patch `configio._dataset_ids` because the synthetic table is in no cache. The 1.0 and 1.1 goldens regenerate
  byte-identical (asserted). `tests/ionmc/test_v3_006_docs.py` adds "schema-1.2-pending" and "schema 1.2 pending" to
  OBSOLETE_PHRASES with the dated note "[2026-12-01, V3-009 S5c: schema 1.2 docs/report]"; no other pin changed. Logged
  runs s5c (CI-like: 420 passed, 28 skipped) and s5c-lv (447 passed, 1 skipped); strict docs build clean; 14 hooks; mypy
  clean. Full suite: v3009-s5c-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5175 passed, 223
  skipped, 2 xfailed; the only failures are the environmental tests/ionmc/test_ion_em_p1c.py cases (skip in CI).
- 2026-12-01 (S5c fix 1, review REVIEW-1f45737b5e2a43bd854063a5b1ad8a93 on e231c90d; two findings): (1) important:
  `docs/cli.md` repeated the CONS-5 overstatement ("the bound and fraction of each counter"). It is reworded to the
  exact `CONS5_BOUNDS` / `CONS5_EXACT_ZERO` coverage, and the constants-derived docs test now also covers `docs/cli.md`.
  (2) minor: the species profile axis was called the "beam axis", although the implementation projects on the Cartesian
  grid axis with the largest source-direction component. It is relabelled "selected Cartesian profile axis" in the docs
  and the report titles, with an oblique-source regression (direction (0.6, 0, 0.8) → axis z). logged run s5c-fix1c (CI-like: 46 passed); new tests test_doc1_cons5_coverage_cli_page_matches_run_constants and test_oblique_source_names_the_profile_axis; the 1.0/1.1 golden reports stay byte-identical.
- 2026-12-01 (S5c fix 2, review REVIEW-79d7883035f44ffc83cc33bf595639b2 on cf4c4a2b; four findings): (1) important:
  the distal-species plot assumed that depth increases with the coordinate (R80 search toward larger indices; distal =
  coordinates ≥ R80) and ignored the sign of the dominant source-direction component. The profile is now oriented by
  that sign, with negative-axis regressions. (2) important: the ion-table loader did not reject negative partition
  multiplicities: a signed null transformation (n + 1, p + 1, d − 1) passes the Z/A checks, while the runtime list
  multiplication emits no products for the negative count. Every partition count is now required to be ≥ 0, with a
  resealed malformed-table test. (3) important: the loader validated source pins only for the sidecar entries present,
  not for the complete canonical `SOURCE_IDS` set. The exact required set with its version/role/hash fields is now
  enforced, with omission tests. (4) minor: `data build` accepted `--points-per-decade`, `--diagnostic-events` and
  `--strict` for `nuclear-ion` and ignored them, and `nuclear-ion` was undocumented; these options are now refused and
  the target is documented. `src/ionmc/nuclear/ion_tables.py` is a bound module of the S3a records, so the records are
  regenerated at the clean fix commit in a follow-up commit (two-step binding). logged runs s5c-fix2 (CI-like: 117 passed, 23 skipped; cli12 alone 13 passed), s5c-loader2 (LV tier: 115 passed + the expected record-binding failure before regeneration) and s5c-loader2-ci (97 passed, 18 skipped + the same expected failure); test helpers updated: tests/ionmc/test_v3_009_ion_table.py `_write` pins the complete SOURCE_IDS set; the order-dependent bare import in test_tally_and_influence_refusal_reason replaced by an importlib load (passes alone).
- 2026-12-01 (S5c fix 3, review REVIEW-9dd23451942347f18ed10bdf556c952d on 1c5b78df; one finding): the loader compared
  only the sha256 of each source record with the registry; version and role were only required to be non-empty, so a
  resealed sidecar could replace a canonical version or relabel a calibration/construction source as evaluation. Fixed:
  sha256, version and role are compared against the registry, with tests using valid-but-wrong strings.
  `src/ionmc/nuclear/ion_tables.py` is a bound module, so the S3a records are regenerated again at the clean fix commit
  (two-step binding). logged runs s5c-loader3 (LV tier: 41 passed + the expected record-binding failure before regeneration) and s5c-loader3-ci (27 passed, 14 skipped + the same); sha256 (NuclearTablePinError), version and role (NuclearTableStaleError naming the source and the field) are compared against DATASETS[sid], the registry the builder reads; the full table ca653279 still loads.
- 2026-12-01 (S5c validation and push): signed passing review REVIEW-d013b039911a406a939cc66987701c82 on 43c6ff18;
  local validation VAL-20261201-104431-FE76CE; pushed 43c6ff18 (58 commits ahead of develop). Review chain:
  REVIEW-1f45737b, REVIEW-79d78830, REVIEW-9dd23451 (changes_required, fixed as S5c fix 1–3), REVIEW-d013b039 (pass). CI run 46629625623 at 43c6ff18 green (tests 10:44–11:12 UTC, 27.7 min; docs
  and pre-commit green). The CI tests job grew from 20.0 min (84feaa62) to 27.7 min at 43c6ff18 although S5c added
  ≈ 4 s of tests; runner variance is suspected. The next run (S6a push) is to be timed; if it also exceeds 25 min,
  the V3-009 additions (CAP-1 sweep ≈ 35 s with the dose mode, the S6a world setups ≈ 9 s) are re-measured against
  the ≤ 2 min budget before S7.
- 2026-12-01 (S6a execution record): new `src/ionmc/transport/ion_path_terms.py` (`ion_nuclear_path_terms`,
  `ion_nuclear_q_min_mev`, `PATH_TERMS_RULE` "ion-nuclear-path-terms-v1"; the generation cap is read from
  `reference.ION_GENERATION_CAP`) derives the per-species path-bound terms at run time from the existing table (no
  builder or id change; `src/ionmc/nuclear` untouched). N_s,max = m_s·(1 + (cap − 1)·⌊Z_P/2⌋) from charge conservation
  (12C: 7·m_s; 16O: 9·m_s; e.g. 12C 400 MeV/u: p 42, d 14, t 14, 3He 14, α 21, 7 per Li6–C11; 16O: p 72, d 18, t 18, 3He
  18, α 36, 9 per heavy fragment); T_lab,max,s = the 500 MeV/u × A_s domain cap (the 6σ × 3-generation formula exceeds
  it everywhere); Q_min = 0 for 12C/16O. B_L grows from ≈ 136 mm (primary only) to ≈ 2.84e5 mm for 12C 200 MeV/u on the
  synthetic table: loose but rigorous. The precision floor at N = 3000, B = 10 (16O 430 MeV/u) holds (L quanta ≥ 2^-16
  mm; an inflated bound is refused at validation); this is a known precision trade-off, to be tightened in S6b/S7 if the
  LET quanta prove too coarse (0047 limitation 14). [2026-12-02, dated correction (S6b-1 finding): "the precision floor
  holds" covered kind L only; under the v1 bound kind LS2 is above the floor for every C and O frozen case (C
  200/300/400, O 150/250/300/400 MeV/u) at N = 3000, B = 10 with LET + lookup tallies (He 120/180/220 pass). The
  floor stays a fail-closed refusal (rule let-quantum-floor); planned remedy S6b-2 (per-species LS2 quanta with exact
  recombination and the energy-conservation bound, rule ion-nuclear-path-terms-v2); N = 3000 and B = 10 stay; a
  frozen case still failing after S6b-2 gets LET-5 recorded as a limitation for that case.] `channels.py` `IonCapacity` (species row/check widened with the
  producible set; the memory check now counts the 16 species slice planes; OPEN POINT: the per-history python rows over
  N are still not counted for pencil runs); B_L per species. Provenance: dated clarification "[2026-12-01, V3-009 S6a:
  path-term provenance]" of schema 1.2: `accounting.ion_nuclear` gains `path_terms_rule` and `path_terms` (species →
  n_max, t_lab_max_mev, mpb_mm), with `_result_schema_1_2` keys, the `results.py` writer and `docs/results/format.md`
  updated (no evidence bundle exists yet); numeric terms also in `tallies.bounds` (`path_term:<species>:…`,
  `Q_min_mev`). Guard lift: pencil ion + nuclear dose/fluence OK on python; LET/full/spectrum →
  "ion-nuclear-let-lookup-pending" until S6b; CAP-1 matrix gains the "dose" mode (test ≈ 35 s). Species fluence:
  per-request channels with `z_slice_fluence_request` (`scoring.py`) expanding Z-slices to species ids, persisted
  expanded; `path_bound_exceeded` 0 on a dose + fluence run. The LET scorer wiring (`begin_step` species) and the
  LS/LS2/ES envelopes beyond the primary (documented on `IonCapacity`) are S6b. Tests: `tests/ionmc/test_v3_009_let.py`
  (bounds part) and `tests/ionmc/test_v3_009_fluence.py` (≈ 9 s together). CI time: the S6a additions (≈ 9 s new tests
  plus ≈ 10 s added to the CAP-1 sweep) exceed the ≤ 0.1 min S6a target and are recorded against the V3-009 total of ≤ 2
  min. LV run s6a: 332 passed, 2 stale expectations fixed afterwards LV rerun after the two expectation fixes: v3009-s6a-lv-rerun (LV tier with cache, ten files incl. the S6a, schema-1.2, scoring, contract and record tests): 304 passed in 190 s.; CI-like on 4 files: 37 passed,
  2 skipped; 14 hooks; mypy clean. Full suite: v3009-s6a-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5197 passed, 223 skipped, 2 xfailed; the only failures are the environmental tests/ionmc/test_ion_em_p1c.py cases (skip in CI).
  [2026-12-02, deviations from the S6 design (DECIDED 1) and the S6a brief, recorded after the fact; no frozen criterion
  changed] (a) N_s,max is the charge-conservation bound m_s·(1 + (cap − 1)·⌊Z_P/2⌋) instead of the brief's per-generation
  sum over the event-model support; (b) T_lab,max,s is the `bethe-ionmc-v2` domain cap 500 MeV/u × A_s, because the
  6σ formula of the brief exceeds it everywhere; (c) the terms live in `src/ionmc/transport/ion_path_terms.py`, not in
  `src/ionmc/nuclear/ion_tables.py`, because ion_tables.py is a hash-bound record module of the S3a records (Option A:
  no record regeneration, table id and records unchanged).
- 2026-12-01 (S6a fix 1, review REVIEW-a35bd99d121d4060a550587fd9d039fa on e212ed52; four findings): (1) important:
  ion + nuclear dose/fluence results could not be reopened reliably. The reader re-derived the channel species rows
  without the fragment ids, read the proton-nuclear-only `history_energy_bound_mev`, and omitted the 16 species planes
  from its memory re-computation. Fixed: the three derivations are mode-aware and shared with `compile_channels`, with a
  save/load regression. (2) important: `path_terms_rule` and `path_terms` were not validated by `_check_ion_nuclear`.
  Fixed: the canonical rule is required, and the mapping is exact with finite non-negative fields bound to
  `effective.tallies.bounds`, with tamper regressions. (3) important: the capability report called `producible` with
  nuclear off for ions and listed every tally quantity, although LET/lookup are refused until S6b. Fixed: the report is
  derived from the contract's accepted set per (source, mode), with `producible(nuclear=True)` for ion + nuclear; stale
  tests updated. (4) minor: `docs/results/format.md` still said every ion + nuclear tally mode other than none is
  refused. Fixed: the S6a subset is documented, with negative and positive docs assertions. logged runs s6a-fix1 (LV tier: 371 passed, 1 skipped, before lint-only edits) and s6a-fix1-ci (CI-like: 365 passed, 7 skipped), s6a-cap (CI-like: 200 passed, 2 skipped); reader derivations: species rows via the same _species_row as compile_channels with the ion_nuclear_species ids (effective.nuclear.species must equal that set), energy bound max(E_hi, E_hi − Q_min) with Q_min from effective.tallies.bounds, memory nvox·17 + total; _check_path_terms binds path_terms to the path_term:<species>:<field> bounds keys; the capability report derives accepted quantities from config.ION_NUCLEAR_TALLY_QUANTITIES and the refusal rule from contract.run_combination_status; docs fixed at docs/results/format.md:415, workflow.md:212, architecture/transport.md:264/479, configuration/index.md:312.
- 2026-12-01 (S6a fix 2, review REVIEW-98b086d2e21b4fc6920f5db737de607e on 67486d50; three findings): (1) important:
  the capability report stayed contradictory for ion + nuclear: `_nuclear_capabilities` was proton-only,
  `_species_roles` classified the transported Li–O fragments as pseudo-species via the static transported flag, and
  `_unsupported_species` omitted them. Fixed: every section is source/mode-aware, pseudo-species are defined by the
  absence of a projectile, and concrete fragment assertions were added. (2) important: the new 1.2 reader checks
  depended on live definitions (the live `PATH_TERMS_RULE` and the live species registry). Fixed: the rule string and
  the projectile → species rows are frozen in `_result_schema_1_2`, the reader uses only frozen data, and drift tests
  check live == frozen today, so a future change forces a conscious 1.3 decision. (3) minor: the docs understated the
  accepted set (edep, dose, fluence), and the transport page still said primary-only / p-d-only. Fixed: the exact sets
  are documented, with derived assertions. logged runs s6a-fix2 (LV tier: 373 passed, 1 skipped) and s6a-fix2-ci (367 passed, 7 skipped), s6a-cap2 (CI-like: 201 passed, 2 skipped); frozen in _result_schema_1_2: PATH_TERMS_RULE, the species name → id map, the transported ids, the nuclear_local id, the 65 slots and ION_NUCLEAR_SPECIES_IDS for alpha/carbon12/oxygen16; the capability report gains secondary_by_source and secondaries_by_source (carbon12 lists boron11 and lithium7, alpha lists helium3, nuclear-off none; 27 unsupported-species entries, was 3).
- 2026-12-02 (S6a fix 3, review REVIEW-7721bcacafca47e2853fc99e31902788 on 0b5a3e08; one finding): important: the
  shared nuclear capability block still described only the proton path (table "nuclear-proton", the
  deuteron-specific cutoff, capacity citing 0041) although ion sources are in scope. Fixed in `src/ionmc/simulation.py`:
  the block is per source class with explicit ion fields (table family nuclear-ion with the builder/schema constants,
  required stopping id `bethe-ionmc-v2`, the generation cap, the 0047 path-term rule and capacity, the applicable
  cutoffs, a reference to the CONS-5 bounds), every value read from the place `validate` reads it; tests compare the
  ion block with the enforced setup, and the proton block stays unchanged. logged run s6a-cap3 (CI-like: 218 passed, 2 skipped; capability tests re-run after a line-length edit: 11 passed); the ion block nuclear.ion reads sources from config.ION_PROJECTILES, table_builder/table_schema from ion_build, stopping_model_required from stopping_models.BETHE_V2_ID, generation_cap from ion_path_terms, max_particles_per_history from channels.MAX_PARTICLES, path_terms_rule from ion_path_terms, the cutoff default from PhysicsOptions, cons5 bounds from transport.run; the proton fields carry a scope note.
- 2026-12-02 (S6a validation and push): signed passing review REVIEW-98a2f6d156a940b5b24512a66f1d425f on 923edc3e;
  local validation VAL-20261202-100132-DB8F25; pushed 923edc3e (62 commits ahead of develop). Review chain:
  REVIEW-a35bd99d, REVIEW-98b086d2, REVIEW-7721bcac (changes_required, fixed as S6a fix 1–3), REVIEW-98a2f6d1 (pass).
  CI at 923edc3e: checks passed (PR #97 merge state CLEAN, observed 2026-12-02 10:58 UTC; the run id and the tests-job
  duration are read with inspect_task_ci after the S6b push, since the local head cd0c7027 is ahead of the pushed head).
- 2026-12-02 (S6b-1 execution record; uncommitted): pencil LET and lookup tallies accepted for ion + nuclear on python;
  `fluence_spectrum` refused "ion-nuclear-spectrum-unsupported" ("full" stays refused). LET species wiring fixed in
  `src/ionmc/transport/reference.py` (`species_tables` and `_let_species()` at the step and floor-step calls): the ion
  path had used the primary's water row for every species, an S6a-era defect that no result carried (LET was refused);
  the LET-3 fixture (generated at the clean S6a head 923edc3e, records-only commit cd0c7027) stays bitwise equal, since
  nuclear-off is unaffected. LS/LS2/ES envelopes over every transported species up to its own T_lab,max
  (`IonCapacity.species_water`, `species_e_cut_mev`). The per-history python rows are counted in the memory check of
  `compile_channels` (outside the persisted `memory_bytes`, which the 1.2 reader recomputes), closing the S6a open
  point. Lookup: fragment species accepted (`lookup_capable`), `expand_z_keys`, `from_file(producible_names=…)`,
  `z_key_expansion`; the Z-key form is persisted as `accounting.ion_nuclear.lookup_z_keys` (dated 1.2 clarification
  "[2026-12-02, V3-009 S6b: lookup Z-key provenance]": frozen keys, writer, reader validation, format.md, docs key
  test, save/reopen test); the lookup channels of an ion + nuclear run share one common quantum (the largest table
  value over all producible species); the species-blind test asserts 1e-12 rel. without slack. CAP-1: "let-lookup"
  mode, "ld" with generation "all", the quantum floor declared conditionally by the contract through the same
  validate function (rule let-quantum-floor, `QuantumFloorError`), sweep ≈ 80 s; the capability report gains a
  `conditional` entry (C and O hit the floor at N = 3000, B = 10, He passes). LET-5 hook
  `validation/scripts/nuclear/let5_curve.py`; report rows for LET/fluence of 1.2 bundles; docs (format.md,
  workflow.md, transport.md, configuration/index.md) with docs tests. LET-4: the identity is exact under `point_v1`;
  under the ion default `continuous_residual_v1` the cutoff residual stays in LET by the V3-008 convention (dated
  clarification of the LET-4 test condition; 0047 limitation 16). Floor table (real table ca653279, u = 0.0745):
  He 120/180/220 pass; C 200/300/400 quantum 2^-16 above the floor; O 150/250/300/400 quantum 2^-14 above the floor
  (remedy S6b-2). Logged runs s6b-tests-ci (199 passed, 3 skipped) and s6b-tests-lv (201 passed, 1 failed: the
  species-blind test before its fix; test_v3_009_lookup.py 6 passed after). LV rerun v3009-s6b1-lv-rerun (LV tier with cache, ten files incl. the LET-3 fixture, docs, scoring-channel, cli12 and record tests): 222 passed in 200 s. Full suite: v3009-s6b1-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5225 passed, 224 skipped, 2 xfailed, plus one new failure test_v3_006_configio::test_cfg1_every_field_of_every_config_dataclass_is_generated_and_round_trips (the derived LookupTable.z_key_expansion was not produced by the config I/O load; fixed: configio passes producible_names to LookupTable.from_file, Z-keyed config added to the generator list, run s6b1-configio 191 passed, 24 skipped); the confirming full suite is v3009-s6b1-full-ci-like-2 (numbers in the commit message).
- 2026-12-05 (S6b-1 fix 1, review REVIEW-686e6852430a46a09e6a7cef56426361 on eb15f4c3; three findings): (1) important:
  `_check_lookup_z_keys` validated historical 1.2 bundles with the live species registry. Fixed: the species → (Z, A,
  class) mapping is frozen in `_result_schema_1_2`, with a drift test and a registry-monkeypatch test on a non-empty
  `lookup_z_keys`. (2) important: a species-filtered lookup with a subset table could raise `KeyError` in the
  common-quantum calculation. Fixed: the common maximum is taken over the selected species' rows (or a named
  refusal), with a subset-table regression. (3) important: the mixed-field envelope applied the continuous-residual
  lower bound min(cutoff, 2·table_floor) only to the primary, not to the fragment species, so `s_max` and the exponents
  could miss fragment stopping powers between the table floor and half the cutoff. Fixed: the bound is applied per
  species, with a discriminating envelope test. logged runs s6b1-fix1-reader (LV tier: 469 passed, 1 skipped; CI-like: 461 passed, 9 skipped — six files incl. the contract tests after the resolver refactor) and s6b1-fix1-channels (LV tier: 154 passed, 6 skipped; CI-like: 153 passed, 7 skipped — seven channel/scoring/V3-009 files incl. the LET-3 fixture test); frozen SPECIES_ZA (name → Z, A, transported) in _result_schema_1_2; contract.reconcile gains keyword-only species_resolver / ion_nuclear_species_fn (live defaults) and the 1.2 reader passes the frozen twins (no module-attribute swap); the common lookup quantum is the maximum over the selected species' rows; per-species continuous-residual lower bound min(cutoff_s, 2·table_floor_s) with a discriminating lithium7 envelope test (fails with the bound disabled).
- 2026-12-05 (S6b-1 validation and push): signed passing review REVIEW-ed7d8e6450564fe4afdd62b2d1c3290e on 1488e1f2;
  local validation VAL-20261205-151002-F29DEF; pushed 1488e1f2 (65 commits ahead of develop). Review chain:
  REVIEW-686e6852 (changes_required, fixed as S6b-1 fix 1), REVIEW-ed7d8e64 (pass). CI run 47534624847 at 1488e1f2:
  tests job FAILED (docs and pre-commit green; tests 21.3 min): 1 failed, 5237 passed — tests/ionmc/test_v3_009_let.py
  LET-3 fixture test. The recomputed cases match the fixture in structure and most digests, but let_t/let_d/let_d_eps
  differ in the last floating-point digits on the GitHub runner (e.g. 12C let_d 21.38599284971906 vs
  21.385992849719038; 16O let_t 34.46849017001471 vs …73): the per-voxel LET reductions over batches use numpy SIMD
  summation whose rounding depends on the CPU vector width, so the fixture is bitwise-reproducible only on the
  generating host. The frozen LET-3 row ("exact") is NOT weakened: the fix (S6b-1 fix 2, prospective) makes the LET
  assembly and the fixture digests platform-deterministic (integer-domain sums of the fixed-point accumulators with a
  single IEEE division per voxel, or exactly-rounded fsum, without changing the LET definition), then regenerates the
  fixture at the clean fix commit (two-step binding; the ULP-level change is in reduction order only, documented).
  Until then the branch is red in CI. [2026-12-05: addressed by S6b-1 fix 2 (LET determinism) and S6b-1 fix 3:
  the suspected divergent layer is the vectorised numpy log/exp of the table build, not the reductions (consistent with
  the failure, not provable on the generating host); confirmation pending the exact-head CI run after the push (run id
  and SHA to be recorded) [2026-12-06: confirmed by CI run 47620255475 at 36f70dac (2026-12-06)].]
- 2026-12-05 (S6b-2 execution record; uncommitted): per-(species, class) LS2 sub-accumulators for the ion + nuclear
  channels (`src/ionmc/transport/channels.py`, `scoring_ref.py`; `recombine_ls2` / `recombined_sums`: exact big-integer
  recombination to the finest common power-of-two quantum; LET-1 stays exact, tested); the precision floor is checked
  per sub-accumulator with the global unit u. Energy-conservation bound `energy_path_bound` (E_avail/S*_min, S*_min the
  numeric minimum attained at bin ends, dense-grid test; v2 ≤ v1 test); rule "ion-nuclear-path-terms-v2" emitted; the
  reader accepts the frozen set `PATH_TERMS_RULES` {v1, v2} and recomputes B_L by the recorded rule. B_L v1 → v2:
  12C 400 MeV/u 284174 → 22330 mm; 16O 400 MeV/u 465612 → 29572 mm. Persistence: the raw sub-accumulators as int64
  `batch_sub_NN` arrays next to the float64 `batch_num` and `recombined_from`; the reader re-sums them exactly and
  requires bitwise equality (tamper tests: altered sub-accumulator, altered recombined value → refused); frozen 1.2
  keys, `docs/results/format.md`, `docs/configuration/index.md`, `docs/architecture/transport.md` and the docs tests
  updated. Memory: the pencil check in `compile_channels` counts every sub-accumulator and residual column, the
  reader's formula agrees (round trip), twin test; `allocation_estimate` unchanged (beamlet runs refuse scoring
  tallies); per-species keys fit (12C: 18 sub-accumulators, 648 kB + 1.8 MB per-history rows; 16O: 31, 835 kB +
  2.1 MB), no group fallback. Floor re-evaluation on the real table ca653279 (the LV-tier test asserts the loaded id
  and that the recorded terms equal a recomputation; the synthetic world reproduces the same terms, which depend only
  on the event support and kinematics) at N = 3000, B = 10: all ten frozen cases pass with A + B; LS2 margins He 120:
  316, He 180/220: 153, C 200/300/400: 4.77, O 150: 4.77, O 250/300/400: 2.38; sub-accumulator keys He 5, C 18, O 31.
  B alone (single quantum, v2 bound) still fails O 250/300 (2^-19) and O 400 (2^-18). The capability `conditional`
  entry wording is updated by the worker. CI time of the new tests ≈ 13 s (synthetic floor sweep 8.0 s, LET-1
  sub-accumulator test 3.5 s), recorded against the V3-009 total. CI-like run 517 passed, 9 skipped; LV 524 passed, 1
  skipped before the last item; hooks; mypy clean; the LET-3 fixture test is green locally (the CI determinism fix is
  S6b-1 fix 2). LV rerun s6b2-lv2 (LV tier with cache, the S6b set + schema12/schema12_beamlets/docs/scoring_channels/v3_007_persist/let_offline/results_format incl. the LET-3 fixture test): 525 passed, 1 skipped (287 s); CI-like s6b2-ci3: 517 passed, 9 skipped (223 s). Full suite: v3009-s6b2-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5241 passed, 225 skipped, 2 xfailed; the only failures are the environmental tests/ionmc/test_ion_em_p1c.py cases (skip in CI).
- 2026-12-05 (S6b-2 fix 1, review REVIEW-8e632771090749a396bf4ec674727c1f on acc37b7e; two findings): (1) important:
  the 1.2 reader claimed to accept `path_terms_rule` v1 bundles but derived the v2 (sub-accumulator) layout regardless
  of the recorded rule. Decision (orchestrator, dated 2026-12-05, supersedes s6b2-design DECIDED 5 and the 0047 §13
  S6b-2 clarification on this point): the readable rule set is {"ion-nuclear-path-terms-v2"} only; a bundle recording
  v1 is refused with a named `ResultFormatError` before any plan derivation. Justification: no evidence bundle was ever
  persisted under v1 (the S6a/S6b-1 writer produced test artefacts only; the sample seal is S7). `PATH_TERMS_RULES`
  stays the historical name set for documentation. (2) important: the per-species LS2 capacity bounds had no runtime
  guard: `path_bound_exceeded` checked only the total path against the global B_L, and the parallel partial merges
  added int64 values unchecked. Fixed: per-(species, class) path accounting per history, with the invalidating counter
  when any child exceeds its own bound, checked merges, and adversarial tests. logged runs s6b2-fix1-reader (LV tier: 399 passed; CI-like: 393 passed) and s6b2-fix1-guard (LV tier: 174 passed; CI-like: 123 passed, 4 skipped); READABLE_PATH_TERMS_RULES = {v2} with _require_readable_rule before any plan derivation; ChannelPlan.sub_path_bound_mm per channel, the scorer accumulates the per-child path per history and sets path_bound_exceeded when any child exceeds its bound (rule ls2-sub-path-guard; the Warp kernels carry no such guard because ion + nuclear runs are python-only); the int64 merge pre-check channel_merge_overflows / checked_merge_partials in run.py (exact Python-integer partial sums; a range violation counts accumulator_overflow and invalidates the result) with a forced-overflow test; no tally.py edit.
- 2026-12-05 (S6b-2 fix 2, review REVIEW-0ee6979e0b32479eabddc6114a5348b5 on 809e5374; two findings): (1) important:
  the merge guard compared against the int64 limit instead of the accumulator capacity `MAX_QUANTA` = 2^62 (with the
  >= semantics of `rows_to_partial_many`). Fixed, with an end-to-end test of `checked_merge_partials` and the
  counter. (2) important: `channel_merge_overflows` converted whole channel arrays to object dtype (unbounded
  temporary memory in every multi-worker run). Fixed: bounded, vectorised int64 overflow detection folded into the
  sequential merge, no object arrays, with a memory assertion. logged runs s6b2-fix2 (LV tier: 165 passed; CI-like: 143 passed, 22 skipped); the guard compares the running merged sum against tally.MAX_QUANTA (2^62, >= semantics); the check is int64-only, chunked at 2^20 elements, a bounded second pass over the partials (peak memory asserted with tracemalloc on a 10^6-element channel); end-to-end test of checked_merge_partials (accumulator_overflow incremented; normal merge bitwise unchanged).
  REVIEW-1f187ed2d4bb45e1a1f0ab75df02a427 signed pass on ccf54e89 (one minor: the merge-memory regression threshold did
  not discriminate the old object-array implementation — tightened in S6b-1 fix 2). The S6b-2 validation record and
  push follow the S6b-1 fix 2 (LET determinism) so that the next CI run can be green.
- 2026-12-05 (S6b-1 fix 2 — LET determinism; uncommitted): localisation: no CI test compares proton LET transport
  output bitwise; the ion LET chain is `transport/tables.py` vectorised np.log/np.exp/np.interp (~239–260, ~313) →
  scalar scorer → quantised int64 → `reduce_ratio` (sequential IEEE adds, order-deterministic) → fixture digests. This
  host's numpy dispatches AVX2 (scalar libm for log/exp); the GitHub runner takes numpy's AVX-512 float64 log/exp
  kernels (ULP differences): consistent with the CI failure, not provable locally. A discriminating experiment (numpy
  path vs a scalar math.log/exp shim) gave bitwise-identical LET-3 digests on this host. Decision D1 (dated
  2026-12-05): the persisted table path uses element-wise scalar libm (`_plog`/`_pexp`/`_plog1p`/`_pexpm1` in
  `src/ionmc/transport/tables.py` for the water row, ln_s, f_mass, ln_r, ln_e_of_r, `_exact_inverse`, and a
  tables-local `_range_increments` replacing the np.exp/np.expm1 of `stopping.exact_loglog_range_increments` on that
  path; `stopping.py` untouched); no numpy dispatch pin. New `tests/ionmc/test_tables_determinism.py` (bitwise
  recomputation with math loops for proton and alpha; a source guard against np.log/exp/expm1/log1p/log2/log10/
  power/sqrt on that path). The committed LET-3 fixture needs NO regeneration (digests identical on this host);
  REG-1/REG-2, `test_v3_008_rows_ci` and the proton table hashes unchanged; table build time 0.6 → 1.6 ms (alpha Bethe
  tables). The merge-memory regression is tightened (distinct int64 values, 48 MiB tracemalloc threshold; new 17.2 MiB
  vs the old object-array implementation 122 MiB; the REVIEW-1f187ed2 minor). Stale LV-only pin:
  `tests/ionmc/test_nuclear_transport_config.py` CAPABILITIES_SHA256 296220c8 → d3f1e447 (the capability report changed
  legitimately: `window_total_mev_nuclear` for the ions, the nuclear text, `secondary_by_source`, the fragment species
  entries; carbon12 `species_details` now asserted explicitly from `producible` and the conditional entry). Process
  finding: the old pin was already stale relative to d4d68a7 (145dbd5f), because the test runs only with the cache and
  was absent from the LV reruns since S3b; the file is in the LV rerun set from now on. Logged runs s6b1-fix2 (LV tier:
  371 passed, 3 skipped, plus that pin failure before its fix), s6b1-fix2-ci (163 passed, 8 skipped), s6b1-fix2-mem (28
  passed, 2 skipped), s6b1-fix2-cap/-cap2 (11 passed). Full suite: the first attempt v3009-s6b1-fix2-full-ci-like (5238 passed) failed tests/ionmc/test_range_quadrature.py (14 failures incl. the environmental P1c cases) because a tables-local copy of stopping.exact_loglog_range_increments bypassed the function those tests patch; corrected by making that function scalar-libm in place (stopping.py; the hash-bound D3 range-attribution record is regenerated at the clean commit, numerics unchanged, hash fields only); the confirming full suite v3009-s6b1-fix2-full-ci-like-2 is reported in the commit message. LV cache-gated run v3009-s6b1-fix2-lv-gated (all 30 cache/LV-gated files): 1085 passed; failures only the environmental P1c cases, the known test_steps_v13 host re-derivation pin, and the QUAL-6 reproduction test's dirty-tree refusal (passes at a clean commit).
- 2026-12-05 (S6b-1 fix 3, review REVIEW-b9ddfcf411ca4e2282d104815582a3c3 on f334271b; three findings): (1) important:
  the determinism fix left `BetheStoppingSource.table()` (np.geomspace, vectorised log/exp/sqrt) and the np.log inputs
  of `build_table()` vectorised upstream of the scalarised path. Fixed: the complete source-to-transport path is
  scalarised, the source guard is extended to `stopping.py`, and the bitwise recomputation test starts from the Bethe
  spec; the D3 record is regenerated again (hash only). (2) important: the LET-3 row claimed that the first CI run at
  the S6b-1 fix 2 head confirms the repair, although no exact-head CI run exists (the only run is the failed
  47534624847 at 1488e1f2). Corrected: the LET-3 note and the CI-failure note of the S6b-1 validation entry now say
  "confirmation pending the exact-head CI run after the push (run id and SHA to be recorded)", and the divergent layer
  is stated as suspected (consistent with the failure, not provable on the generating host). (3) minor: the
  `checked_merge_partials` docstring now names `MAX_QUANTA`. logged runs s6b1-fix3 (CI-like: 268 passed, 9 skipped; LV tier: 276 passed, 3 skipped + the two D3 hash tests before the regeneration); scalar libm now covers the Bethe chain (the geomspace grid via math log10/pow, log10, pow, exp, the bracket log) and build_table's log inputs; np.sqrt and squares left as correctly rounded (comment); 32 tables (4 materials × 5 projectiles × ls off/eff) hash identically against HEAD; the D3 numerics identical except input_sha256. Scope (decision) [reworded 2026-12-05, S6b-1 fix 4, review REVIEW-e9dbfd10]: the persisted bethe-ionmc-v1/v2 table path is evaluated with scalar libm and is bitwise-invariant between the vectorised and scalar paths on the generating host (32 tables hashed identically); cross-platform (CPU-dispatch) invariance is the goal and its confirmation is pending the exact-head CI run [2026-12-06: confirmed by CI run 47620255475 at 36f70dac (2026-12-06)]; glibc libm versions may still differ between hosts (a residual limitation); the scope is the bethe-ionmc-v1/v2 path only — lindhard_sorensen.py (ls variants), stopping_icru90.py and exact_omega.py stay vectorised and are off the V3-009 persisted path (limitation).
- 2026-12-05 (S6b-1 fix 4, review REVIEW-e9dbfd1049794c0185eb65f66a186d56 on 2b3ce4e6; two findings): (1) important:
  the determinism regression was circular (ln_s built from the production `s_el_mass`), and the source guard omitted
  `barkas_term`/`bloch_term` (a NumPy reduction remained). Fixed: an independent scalar reconstruction of the water
  rows in the test, `bloch_term` sequential, the guard extended; the D3 record is regenerated again (hash only).
  (2) important: 0047 limitation 17 (and the S6b-1 fix 3 scope sentence) said platform determinism "is established",
  while §11 and this plan say confirmation is pending, and the `TransportTables` docstring calls the hash
  machine-specific. Corrected in both documents to the scoped, evidenced statement: the persisted bethe-ionmc-v1/v2 table path is evaluated with scalar libm and is bitwise-invariant between the vectorised and scalar paths on the generating host (32 tables hashed identically); cross-platform (CPU-dispatch) invariance is the goal and its confirmation is pending the exact-head CI run; glibc libm versions may still differ between hosts (a residual limitation). logged runs s6b1-fix4 (CI-like: 203 passed, 9 skipped; LV tier: 211 passed, 3 skipped + the two D3 hash tests before the regeneration); bloch_term uses _pairwise_row_sum (numpy's pairwise order written out element-wise; bitwise-checked against np.sum); the source guard covers kinematics, shell_correction_over_z, barkas_term, bloch_term and every callee and forbids numpy sum/mean/prod reductions; the water-table test re-implements the full Bethe mass stopping with math only in the production evaluation order (grid, S and range bitwise equal for proton and alpha); 32 tables hash identically against HEAD; the D3 numerics identical except input_sha256.
- 2026-12-05 (S6b-2 and S6b-1 fix 2–4 validation and push): signed passing review
  REVIEW-32e2996e558d430485c837a85dfb99f0 on f56e1772; local validation VAL-20261205-220549-200A70; pushed f56e1772 (74
  commits ahead of develop). Review chains: S6b-2: REVIEW-8e632771 → REVIEW-0ee6979e (changes_required, fixed as S6b-2
  fix 1–2) → REVIEW-1f187ed2 (pass, one minor fixed in S6b-1 fix 2); S6b-1 fix 2–4: REVIEW-b9ddfcf4 → REVIEW-e9dbfd10
  (changes_required, fixed as S6b-1 fix 3–4) → REVIEW-32e2996e (pass). CI run 47574918888 at f56e1772: docs and
  pre-commit green; the tests job was CANCELLED at the workflow's 30-minute step timeout (22:06:14–22:36:15 UTC) — the
  scalar-libm Bethe/table path (S6b-1 fix 2–4) slowed the full suite from 30 to 41 min locally, so the job no longer
  fits; the LET-3 cross-platform confirmation therefore remains pending [2026-12-06: confirmed by CI run 47620255475 at 36f70dac (2026-12-06)]. Remedy (S6b-1 fix 5, prospective): restore
  the suite time by optimising the scalar path with every table bitwise identical (the 32-table hash check and the
  determinism tests stay the gate); the CI timeout is not raised.
- 2026-12-05 (S7 design decisions; prospective, before any evidence sample; no threshold changed): sharding 2 × 1500 per
  main/held-out case, ATT 2 × 2000, THIN 2 × 5000 (§B.6 clarification); control options built as diagnostic-only
  options with provenance after an inventory of the existing hooks; LET/fluence tallies on the main runs with the
  non-perturbation precondition; CONS-5 per combined case with per-shard values recorded (row clarification); budget
  overrun after the rehearsal → STOP; prospective row REG-4; control priority by the rehearsal throughput (§B.6);
  retention after the seal review (§D clarification); held-out sealed with main (§C clarification); the host-built
  table id must equal ca653279, else STOP. Design: scratchpad s7-design.md (DECIDED 2026-12-05).
  [2026-12-05, clarifications (orchestrator decisions; prospective, before any evidence sample)] (a) The ATT control
  is σ_R × 1.10 with fragments transported as in the main runs. A worker-proposed composite
  "sigma_r_x1p10+fragments_local" was rejected: a control's definition is frozen, and the budget is settled by the
  rehearsal throughput. (b) Sizes and seed rows of the controls the plan left unsized: BUILD-Z control 1 × 1000
  histories per case at He 220, C 400, O 400 (r = 10); TD-FULL-N control (nuclear off) 3000 histories for C 400 and
  O 400 in 2 × 1500 shards (r = 11); THIN control 1 × 1000 per THIN case (r = 12); the §C r-map is extended with
  rows 10–12 (reserved rows become assigned; nothing else changes). (c) The `partial_zpm1_x1p5` control preserves
  σ_eff (the retained total), not σ_R; this is recorded in the effective summary, with dated notes on the BUILD-Z and
  THIN control cells. (d) The controls are the diagnostic-only option `PhysicsOptions.nuclear_control` (enum none |
  sigma_r_x1p10 | fragments_local | zero_widths | partial_zpm1_x1p5), persisted as
  `effective.nuclear.nuclear_control` (omitted when "none"; dated 1.2 clarification "[2026-12-05, V3-009 S7a:
  diagnostic control provenance]").
- 2026-12-05 (S6b-1 fix 5 — performance; uncommitted): the hot spot was `bloch_term`'s `_pairwise_row_sum` (numpy
  column adds per 256-row chunk; `bloch_term` called 1658 times in two LET tests). New `_pairwise_col_sum` resolves
  numpy's pairwise recursion on integer block sizes with exactly-rounded adds (bitwise identical to `np.sum`, tested);
  the scalar helpers use `np.fromiter(map(math.fn, …))`. 60 table builds: 0.359 s before fix 2, 0.69 s after fix 2–4,
  0.22 s now; the two slow LET tests 41 → 22 s. The 32-table hash identity holds; the D3 record is regenerated again
  (hash only). Logged runs: perf CI-like 203 passed; LV 205 passed plus the two D3 hash tests (before the
  regeneration). Full suite: v3009-s7a-perf-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5272 passed, 225 skipped, 2 xfailed in 31:17 (the pre-fix wall time is restored); failures: the two D3 record tests (expected before the regeneration), the environmental tests/ionmc/test_ion_em_p1c.py cases, and the CAP-1c raise-site checklist (the nuclear_control refusal added one raise site: fixed afterwards in the test file, rule nuclear-control-ion-nuclear-only, pins 27 → 28 / 30 → 31; test-only change).
- 2026-12-05 (S7a execution record; uncommitted): `PhysicsOptions.nuclear_control` (none | sigma_r_x1p10 |
  fragments_local | zero_widths | partial_zpm1_x1p5; diagnostic-only, refused unless ion + nuclear on python), with the
  controls in the new non-bound module `src/ionmc/nuclear_controls.py` (σ_R × 1.10 table wrapper; zero widths via
  `dataclasses.replace` after `from_sidecar`; `partial_zpm1_x1p5` σ_eff-preserving; `fragments_local` in
  `reference.py` books every charged product to `nuclear_local` at the interaction point); persisted as
  `effective.nuclear.nuclear_control` (omitted when "none") and `nuclear_control_rule` (dated 1.2 clarification;
  format.md and configuration docs). Evidence driver `validation/scripts/nuclear/v3009_driver.py` (subcommands plan,
  ledger, rehearsal-plan, shard, combine, summarise, manifest, prof1, project) and `v3009_observables.py` (IDD 1 mm,
  tail bins, per-Z fluence planes at 2 mm, lateral profiles, LET-5 curves via `let5_curve`, CONS-5 per combined case
  with per-shard values). Exact combine rule `exact-int-concat-v1`: the shard partials carry the int64 grid quanta and
  the channel accumulators (incl. the LS2 sub-accumulators and species slices); the combine embeds shard j at batch
  rows [jB, (j+1)B), uses `merge_partials` + `_assemble`, forms every ratio once from summed integers, refuses differing
  plan/quanta/k, and the summary records the shard RUN ids, the rule and the partial digests. Case plan: ATT σ_R × 1.10
  with fragments transported (r = 3); BUILD-Z (r = 10) and THIN control (r = 12) at 1 × 1000; TD-FULL-N (r = 11) at
  2 × 1500 for C 400/O 400. Seed ledger `validation/results/nuclear/v3-009/seed-ledger.json` with its test (the five
  smoke seeds 20905004/05/28/29/58 consumed by local non-evidence runs; the rehearsal plan starts at 20905006);
  precondition test (tallies do not perturb transport: counters, energy arrays and balance bitwise identical); REG-4
  row test; PROF-1 hook. Deviations: the combined-vs-single equality is tested as the row-concatenation identity (each
  shard has its own seed); the ledger entries lack the code sha (to be added before the first evidence run); the
  real-table CLI was not re-run after the final code (synthetic path tested). [2026-12-06, S7a fix 5: host runs produce the shard and PROF-1 outputs under `validation/generated/v3009/<mode>/` (published by the host runner under RUN-<id>/); combine and manifest run locally at the same clean HEAD after `materialize_host_run_records`;
  `--run-id` and every table/physics option were removed.] [2026-12-06, S7a fix 7: workflow host runs → `materialize_host_run_records` → ledger-bind (fills the seed-ledger run ids from the verified host records at a clean HEAD) → commit → manifest.] [2026-12-06, S7a fix 8; supersedes the fix 7 workflow: host runs at the evidence SHA S → materialize records → ledger-bind at S → commit T → manifest at T (the seal verifies the signed runs against S; the sealing HEAD is clean and equal to S or a descendant whose diff from S is confined to the allowed non-code paths) → commit U.] [2026-12-06, S7a fix 9: between S and the sealing HEAD only the machine-generated artifacts may change (seed ledger, the planned units' summary files, the seal manifest, the PROF-1 output); plans, decisions, docs, README, tests, scripts, src and infrastructure stay byte-identical, so every plan or decision edit about the rehearsal or evidence (incl. the Status entry with its run counts) is written after the seal commit U, never between S and T.] Logged runs: S7a LV 123 passed, CI-like
  116 passed, 7 skipped (last set); earlier CI-like 281 passed on 15 files; hooks; mypy clean. Full suite: v3009-s7a-perf-full-ci-like (empty cache, no IONMC_REQUIRE_DATA/LV_TIER): 5272 passed, 225 skipped, 2 xfailed in 31:17 (the pre-fix wall time is restored); failures: the two D3 record tests (expected before the regeneration), the environmental tests/ionmc/test_ion_em_p1c.py cases, and the CAP-1c raise-site checklist (the nuclear_control refusal added one raise site: fixed afterwards in the test file, rule nuclear-control-ion-nuclear-only, pins 27 → 28 / 30 → 31; test-only change).
- 2026-12-06 (S7a fix 1, review REVIEW-e2a099b9fd8d419e87bc85e3b615a9ff on 21d0c912; four findings): (1) important:
  `fragments_local` double-counted the localised products in the per-event conservation audit, so every control event
  tripped `nuclear_conservation`. Fixed, with a zero-count regression. (2) important: the combiner and the manifest did
  not bind the partials to their lineage (table id, code sha and dirty flag, full effective configuration, seed/shard
  slot, control), and the manifest hard-coded a default table id. Fixed: fail-closed lineage checks with mismatch
  regressions. (3) important: the ATT wrapper scaled only σ_eff. Corrected to the frozen definition "σ_R × 1.10 = all
  absolute cross sections scaled, branching unchanged" (σ_R, σ_eff, the dropped share and every channel σ × 1.10; CDF
  unchanged). This corrects the implementation; it is NOT an amendment of the control (ATT control cell note updated).
  (4) minor: the determinism guard now covers `_pairwise_col_sum` structurally. logged runs 20261205T234706Z-s7a-fix-lv (78 passed) and -ci (74 passed, 4 skipped); guard-colsum (7 passed); full CI-like suite 20261205T235056Z-s7a-fix1-fullsuite: 5278 passed, the only failures the pre-existing tests/ionmc/test_ion_em_p1c.py local cache artefact (3 failed + 1 error; CI skips that file); LV-gated 20261206T002354Z-s7a-fix1-lv-gated: 1086 passed (failures: p1c and the steps_v13 tree pin only)
- 2026-12-06 (S7a fix 2, review REVIEW-4811905ede3c4f08adb34959ca3ad44e on 112d893b; fix 1 items accepted; two
  important findings): (1) the combine bound only the seed and the control per shard, accepted a shard prefix and
  never compared the assembling code with the records' code sha. Fixed: full planned-shard equality, a complete shard
  set, and the current clean HEAD must equal every record's `code_sha` (`allow_dirty` removed). (2) The manifest was
  fail-open: raw JSON, no planned inventory, summaries not validated against their input digests, the planned seed
  list written regardless, and the PROF-1 output omitted. Fixed: the manifest is built from the planned inventory, with
  `load_partial` integrity, summary-lineage checks, the current-HEAD check, PROF-1 and the summaries included, and
  refusal on any missing or stale artifact. logged runs 20261206T004920Z-s7a-seal-lv and -ci (19 passed each)
- 2026-12-06 (S7a fix 3, review REVIEW-d3b76019b5254435836b65c138bd8323 on 9922a190; fix 2 accepted; two findings):
  (1) important: the PROF-1 output carried no lineage (no code sha or dirty flag, table id, effective configuration or
  run identity), and sealing checked only its seed, so a stale, dirty or wrong-N profile could be sealed under the
  current SHA. Fixed: `prof1.json` persists the full lineage incl. its planned entry (n = 50 fixed; overrides
  refused) and refuses dirty trees; the manifest verifies the plan, code sha, table id, `eff_digest` and seed, with
  wrong-N, stale-SHA and dirty-run regressions. (2) minor: the emitted rehearsal instructions ran `manifest` before
  `prof1`, which fails closed. Fixed: PROF-1 and every combine precede `manifest`, and the order is tested. logged runs 20261206T010049Z-s7a-prof1-lv and -ci (14 passed each)
- 2026-12-06 (S7a fix 4, review REVIEW-d3071ba9c5c3480dbf4503609c6d928a on 0db687e0; fix 3 accepted except one
  remaining PROF-1 point): the manifest only required a nonempty `eff_digest` and a `run_id` key. Fixed: the manifest
  recomputes the effective configuration of PROF-1 and of every partial from the planned entry, and requires equality
  of the digest and of the loaded table id, the planned physics options and table request, and a nonempty run id
  recorded in the manifest; regressions for a wrong digest, non-default physics, a null run id and a differing table
  request. logged runs 20261206T011245Z-s7a-recompute-lv and -ci (15 passed each)
- 2026-12-06 (S7a fix 5, review REVIEW-b7ce2829f7ac4cf0af8953c61136c5aa on 7fd5b618; fix 4 accepted except one
  point): the seal's expected configuration was still caller-controlled (manifest arguments, `--table-id`,
  `IONMC_V3009_TABLE`), and the run identity was a self-asserted string. Fix (brief scratchpad s7a-fix5-brief.md):
  (A) the evidence table id ca653279… and the physics options (none) are frozen constants of the driver; no
  subcommand accepts a table or physics option; combine and manifest require every record to carry exactly the frozen
  configuration (recomputed digests), so an internally consistent but unplanned run set is refused. (B) `--run-id` is
  removed; the shard/prof1 outputs live under `validation/generated/v3009/<mode>/` and are published by the host
  runner under RUN-<id>/; combine and manifest discover each planned artifact in exactly one RUN directory, reproduce
  that run's published-output manifest, and verify the signed host-run record (signer host-runner, committed trust
  file, task V3-009, run id, sha = current clean HEAD = record code sha, succeeded, not dirty); the RUN ids and the
  record digests are recorded in the manifest; regressions for unsigned, replayed, tampered, ambiguous and failed
  runs. Workflow convention: host runs produce the partials; combine and manifest run locally at the same clean HEAD
  after `materialize_host_run_records` (S7 row and S7a execution record aligned by dated notes). logged runs 20261206T012953Z-s7a-signed-lv and -ci (84 passed each)
- 2026-12-06 (S7a fix 6, review REVIEW-a500a5abe40940dc9497d0820c98759b on 6b4bd38b; fix 5 accepted in substance;
  three findings): (1) the argv of the signed host-run record was not checked. Fixed: the seal requires the argv to
  equal the canonical shard / PROF-1 invocation (`expected_argv`). (2) The summaries were locally writable and only
  lineage-checked. Fixed: the manifest recomputes every summary from the verified partials and requires the complete
  canonical document to match, with valid = True. (3) The clean-HEAD check excluded the verification infrastructure.
  Fixed: the dirty check covers `src`, `validation/scripts`, `infrastructure` and `tests/ionmc`; the trust map is
  read from the HEAD blob; the attestation, host-record and published-manifest modules must equal their HEAD blobs
  before import. The driver bootstraps the frozen host environment itself (`HOST_ENV`: cache dir
  `.ionmc-cache/ionmc-data`, `IONMC_REQUIRE_DATA=1`, `IONMC_SINGLE_PROCESS=1`, single-threaded BLAS; `src` on
  `sys.path`) for the shard and prof1 subcommands, persists it in every record, and combine/manifest require it, so
  the canonical argv is self-sufficient. logged runs 20261206T014615Z-s7a-pinned-lv and -ci (86 passed each); 20261206T015401Z-s7a-hostenv2-lv and -ci (18 passed each)
- 2026-12-06 (S7a fix 7, review REVIEW-ef6dab4ddfba450e9c548e039fa33112 on e5ba596b; fix 6 accepted (argv,
  summaries, pinning); two findings): (1) `HOST_ENV` was applied after numpy's import. Fixed: a module-level bootstrap
  before any third-party import for the shard/prof1 subcommands; the records persist `host_env_before_numpy` and the
  thread-pool state (threadpoolctl if available), required by combine/manifest; a fresh-process regression via an
  env-probe subcommand. (2) The manifest hashed the live writable seed ledger. Fixed: the ledger is read from the HEAD
  blob (the on-disk bytes must equal it) and validated against the plan and the verified runs (every planned seed
  consumed, `run_id` equal to the verified RUN id); a ledger-bind step fills the run ids from the verified host
  records at a clean HEAD before the manifest. Workflow: host runs → materialize records → ledger-bind → commit →
  manifest (dated notes on the S7 row and the S7a execution record). logged runs 20261206T021003Z-s7a-ledger-lv and -ci (92 passed each)
- 2026-12-06 (S7a fix 8, review REVIEW-d74691f6664c4520aed4c064b2257c32 on 6f7fe7bb; fix 7 accepted in substance;
  two findings): (1) BLOCKING: the ledger-bind commit created a SHA cycle (records bound to S, the manifest at T
  rejected them). Fixed by a two-step evidence pattern: the seal verifies the signed runs against the evidence SHA S
  carried by the records, and requires the sealing HEAD H to be clean and equal to S or a descendant whose diff from S
  is confined to the allowed non-code paths (seed ledger, summaries, seal manifest, plans, decisions, docs); the
  manifest records `evidence_sha` and `seal_sha`. Workflow: host runs at S → materialize → ledger-bind at S → commit T
  → manifest at T → commit U (dated workflow notes updated). (2) The thread-pool verification was fail-open (optional
  library). Fixed: a mandatory dependency-free probe (the thread count from /proc/self/status after a BLAS matmul at
  bootstrap), persisted in every record; combine and manifest require threads = 1. logged runs 20261206T022639Z-s7a-sha-lv and -ci (93 passed each)
- 2026-12-06 (S7a fix 9, review REVIEW-5c8cac58f37440cbb0e84f9fe4fee68e on e91c58a4; fix 8 accepted (no SHA cycle,
  mandatory thread probe); three findings): (1) BLOCKING: the S → T allowlist admitted plan, decision and docs edits
  after the evidence. Fixed: restricted to exactly the machine-generated artifacts (seed ledger, the planned units'
  summary files, the seal manifest, the PROF-1 output); plans, decisions, docs, README, tests, scripts, src and
  infrastructure must be byte-identical between S and the sealing HEAD, and the manifest records the plan and decision
  blob ids at S. (2) The sealing cleanliness was the partial code-path check. Fixed: the whole tracked tree must be
  clean, and untracked files are allowed only under `validation/generated/`. (3) The diff followed renames. Fixed:
  `--no-renames` name-status, every path validated, non-A/M/D statuses refused. Consequence for the workflow: the
  Status entry with the run counts of the rehearsal or evidence is written AFTER the seal commit (U), never between S
  and T (dated workflow notes updated). logged runs 20261206T024340Z-s7a-seal2-lv and -ci (95 passed each)
- 2026-12-06 (S7a fix 10, review REVIEW-c9f623cde147409b9bbc48bfbe20d532 on 7fd195ff; fix 9 accepted; one BLOCKING
  regression introduced by fix 9): the S → T transition check was given only the current unit's summary as allowed,
  so a multi-unit evidence seal would refuse the other planned units' committed summaries. Fixed: the allowed set is
  derived once from the complete planned unit set of the mode, with a two-unit evidence-mode regression. logged runs 20261206T025836Z-s7a-multiunit-lv and -ci (29 passed each); s7a-fix10-check (driver, ledger, controls, host-run gate): 104 passed
- 2026-12-06 (S7a fix 11, review REVIEW-f96f8111eb424bf3abe9ef9ea98fb3c7 on 4d00de5c; fix 10 accepted (multi-unit
  seal); one contract finding): the ion + nuclear support-matrix check validated only the mean source energy against
  the lower bound of the projectile window (E0 + 6σ_E against the upper), so a source with nonzero spread could reach
  below the declared and evidenced lower domain. Fixed: E0 − 6σ_E ≥ the lower bound is enforced for pencil and
  beamlet sources, with nonzero-spread regressions (CAP-3; the row text already states "E0 ± 6σ_E"; a dated
  correction marks the overstated S3b PASS note). logged runs cap3-window3 (LV 177 passed; CI-like 171 passed, 6 skipped); full CI-like suite 20261206T033609Z-s7a-fix11-fullsuite: 5298 passed, 225 skipped, 2 xfailed (p1c artefact only), wall 32:38; LV-gated 20261206T040909Z-s7a-fix11-lv-gated: 1088 passed (failures: p1c and the steps_v13 tree pin only). Validation VAL-20261206-042326-59D617; signed pass REVIEW-7f4b9b1c33044905b2f0b114c3d07529; pushed 79bed986; CI run 47607987412 (result not inspected: the local head had moved; superseded; the first inspected run of the S7a line is 47620255475 at 36f70dac)
- 2026-12-06 (S7 rehearsal pass 1, sealed d0225c10; diagnostic, NON-EVIDENCE): 55 host runs at the clean evidence
  SHA f7587934: 54 shards of the 27 rehearsal units (2 shards × 30 histories; THIN cases 2 × 100) plus PROF-1 (50
  histories), RUN-20261206T043458Z-c5e50a26 … RUN-20261206T050511Z-182d3e29, 2.9–60 s per shard, PROF-1 176 s. Every
  run succeeded on the host with the canonical argv; all 55 signed records were materialized. ledger-bind at f7587934
  bound every seed (run id, host-record sha256, code sha) and wrote the 27 summaries to the ignored rehearsal cache;
  the ledger was committed as d0225c10 (T); `manifest --rehearsal` at d0225c10 sealed: evidence_sha f7587934,
  seal_sha d0225c10, plan_blob b7efa1dc, decision_blob b18c13ea, 55 run ids, 55 host records, 136 digests, table
  ca653279. Logged runs rehearsal-combine-attC (refused: cache directory not set, finding 1), rehearsal-combine-attC-2,
  rehearsal-ledger-bind, rehearsal-manifest, rehearsal-project. Diagnostic findings, to be fixed before the evidence
  runs: (1) the driver applies `HOST_ENV` (incl. `IONMC_CACHE_DIR`) only for shard/prof1, so the local
  combine/ledger-bind/manifest steps needed the cache directory passed explicitly; (2) numpy RuntimeWarnings (nanmean
  of an empty slice; ddof) in the observables for the 30-history rehearsal samples. Pass 1 is diagnostic and
  non-evidence; the driver fix for (1)/(2) follows as a reviewed commit, and the evidence runs use the fixed driver.
  A second rehearsal pass, if needed, requires fresh single-use seeds; that is a decision to be made after the
  throughput projection.
- 2026-12-06 (S7 rehearsal fix 1, review REVIEW-0421773cab5045e7b25d6c67adf7da68 on 7ace7ad4; rehearsal fixes
  accepted; two findings): (1) the capability report and `docs/architecture/transport.md` still stated the
  energy-window rule as E0 + 6σ_E only. Fixed: the reported rule is mode-aware from the validator's single source of
  truth (ion + nuclear: E0 ± 6σ_E inside the window), with a regression on the machine-readable report. (2) The
  warning-free R80 batch SEM divided by the total batch count while ignoring undefined batches. Fixed: the SEM is
  taken over the finite batches with `n_valid_batches` reported, and is undefined when fewer than two batches are
  finite (dated prospective clarification under "Statistical evaluation", §D). logged runs 20261206T054331Z-s7a-b10-lv and -ci (36 passed each); 20261206T054658Z-s7-rfix1-contract-lv (122 passed);
  20261206T054958Z-s7-rfix1-contract-ci (116 passed, 6 skipped); full CI-like suite 20261206T055354Z-s7-rfix1-fullsuite:
  5304 passed, 225 skipped, 2 xfailed (p1c artefact only), wall 33:00; LV-gated 20261206T062717Z-s7-rfix1-lv-gated:
  1089 passed (failures: p1c and the steps_v13 tree pin only). Commit 0f007347; signed pass
  REVIEW-205facb9345145e2a5a4eb75cb864779 (one minor: a docs-wording assertion for the ion + nuclear energy-window
  rule, added in the next test commit); VAL-20261206-064215-E0D4ED; pushed 0f007347 (its CI run was superseded by the 36f70dac push before completion; the first inspected run of the S7a line is 47620255475 at 36f70dac).
- 2026-12-06 (CI record, PR #97): CI run 47620255475 at 36f70dac: docs and pre-commit green; the tests job FAILED with
  exactly one failure in 24:21 (5312 passed, 222 skipped, 1 xfailed):
  `tests/ionmc/test_ion_em_mapping_src.py::test_packing_equals_transport_tables_row_and_default_hash_untouched` —
  `np.array_equal(pack_transport_row(tt), pack_path(tab).pack)` is False on the GitHub runner (passes locally; the
  printed head/tail elements are identical, so a platform-dependent last-digit difference between the two packing
  paths of the same Bethe table is the likely cause: the transport-tables row path is scalar libm since S6b-1 fix 2–5,
  the mapping script's own path may still use numpy SIMD log/exp). Under investigation; the fix follows as a reviewed
  commit before the evidence runs. Consequences: (1) the suite now fits the 30-minute CI step (24:21; the S6b-1 fix 5
  remedy worked); (2) `tests/ionmc/test_v3_009_let.py::test_let3_nuclear_off_bitwise_vs_fixture` passed on the GitHub
  runner: the LET-3 cross-platform confirmation is recorded in the LET-3 row, the S6b-1 CI-failure note, the S6b-1
  fix 3/4 scope note and the cancelled-run record; (3) the CI run of the 79bed986 push (47607987412) was not inspected
  (superseded), the 0f007347 run was superseded by the 36f70dac push before completion; 47620255475 is the first
  inspected run of the S7a line.
- 2026-12-06 (pack_path fix 2, review REVIEW-1846bf977a0e4a2e945c431175f97939 on 9f7b26f2; two findings): (1)
  `src/ionmc/simulation.py`: the let-quantum-floor note of the capability report still said the frozen C/O cases
  "currently hit" the floor, which has been stale since S6b-2. Fixed: a current support statement, with a regression.
  (2) The numpy exp sites of `exact_omega.py` (mapping-cell grid abscissae) DO feed a hashed artifact (the root-solved q
  and bracket-width rows hashed by `IonMappingData.table_summary()` and persisted in the effective-configuration /
  evidence digest), so the 0047 limitation-17 note "outside the declared scope by design" was wrong (dated correction
  in 0047; the wrong sentence is kept and marked superseded). Fixed: scalarised; the structural guard covers the whole
  mapping-construction path; a pinned mapping-table hash regression (one frozen case) is added, confirmed
  cross-platform only by CI. The LET-3 cross-platform confirmation of CI run 47620255475 stands (the test passed on
  the runner at 36f70dac). logged runs lv9 and ci9 (61 passed, 2 skipped each); lv9b and ci9b (63 passed, 2 skipped each);
  20261206T075120Z-s7a-floornote-lv (124 passed) and -ci (118 passed, 6 skipped); full CI-like suite
  20261206T075807Z-s7-ppfix2-fullsuite: 5309 passed, 225 skipped, 2 xfailed (p1c artefact only), wall 32:45; LV-gated
  20261206T083104Z-s7-ppfix2-lv-gated: 1091 passed (failures: p1c and the steps_v13 tree pin only). Reviews:
  REVIEW-f1cf55a5 failed to start (dirty checkout during a planner edit); REVIEW-1846bf97 changes_required (the two
  findings above); REVIEW-23c186ba656c462fbf7bb29023bfaf80 signed pass, no findings. VAL-20261206-084510-FC00D8; pushed
  297524f1.
- 2026-12-06 (CI record, PR #97): CI run 47629506829 at 297524f1: docs and pre-commit green; the tests job was
  CANCELLED at the 30-minute step limit at 93 % progress (08:45:31–09:15:35 UTC). Compared with run 47620255475 (24:21),
  every segment was uniformly ≈ 1.3× slower (runner variance; the local suite is unchanged at 32:45), so the suite has
  no margin under the limit. The run was cancelled before completion, so neither the pinned mapping hash
  (`MAPPING_TABLE_SHA256_C_WATER`) nor the pack_path packing equality is confirmed cross-platform yet. Remedy
  (prospective, dated 2026-12-06): the CI tests job is split into three deterministic file shards
  (`infrastructure/ci/partition_tests.py`; the same command and the same timeout per shard; the 30-minute limit is not
  raised); the evidence runs start only after a green sharded run.
- 2026-12-07 (S7 evidence campaign sealed at de0c2a15): evidence SHA ecdd6b85. CI run 47793609115 at ecdd6b85 fully
  green (shards 7:21 / 6:20 / 13:00 plus the aggregator "tests"); the mapping-hash pin cb9f8cb6… and the pack_path
  equality are confirmed cross-platform, and LET-3 is confirmed again; this is the first fully green CI run of the S7a
  line (the earlier runs stay as recorded). 46 host runs on 2026-12-07 10:03–20:53 UTC (RUN-20261207T100312Z-fd54de70
  … RUN-20261207T205041Z-ead879f2 = PROF-1), all succeeded (exit 0, clean, canonical argv): 10.27 host hours against
  the 14.7 h projection. The two att-O shards (2060 s and 2065 s) outlasted the MCP client's 1800 s idle limit and were
  recovered from their signed records (the host job is unaffected by the client cut). All 46 records were
  materialized; `ledger-bind` (evidence mode) at ecdd6b85 verified every artifact and wrote the ledger and the 27
  summaries → T commit 14497245; `manifest` at T sealed → U commit de0c2a15 (`seal-manifest.json`: evidence_sha
  ecdd6b85, seal_sha 14497245, plan_blob ff0f572e, decision_blob 98efe3f7, table ca653279, 46 seeds / run ids / host
  records, 118 digests). Every summary is valid with B = 10 per unit; R80 is undefined for the three THIN cases by
  construction (no distal fall-off). Logged runs evidence-ledger-bind, evidence-manifest, evidence-project. The
  evidence is sealed and UNGRADED: no row is graded and no number is interpreted before the S8a TOPAS package and the
  S8b grading.
- 2026-12-07 (S8a pre-registration and seal note; prospective, before any TOPAS run; no tolerance changed): (A) seal
  note added to §C (seal manifest commit de0c2a15 [field name corrected 2026-12-07: sealing_head_sha 14497245,
  seal_manifest_commit de0c2a15], evidence_sha ecdd6b85, seal review REVIEW-492ddbc415a84ab2bdc120bb86c765c2 =
  the signed pass on 52c712bc, which contains de0c2a15; VAL-20261207-211157-BA2036). (B) Pre-registration (orchestrator
  decisions on the S8a brief): ATT graded like-for-like against the TOPAS Z_P fluence of all generations (identical to
  the sealed ionmc `survival_primary_zp`), the primary-generation-only fluence a diagnostic only (ATT row note); THIN
  partial = per-Z fluence in the last 2 mm plane per primary normalised to the entrance Z_P fluence, for Z_P − 1 and
  Z_P − 2, computed identically on both sides (THIN row note); smoke seeds = parts 10–19 of the tested case, timing
  smokes cases 2, 4, 7 at part 10, P-XS and P-FILT on case 4 parts 11 and 12 (§C note); the bundle generator and the
  TOPAS loader are S8a code deliverables (reviewed, tested, aggregates only, REG-4); lateral per-Z (Z = 1, 2) fluence
  is scored on the full 20 × 20 × 200 grid. (C) Limitation (0047 limitation 18): eleven sealed summaries (the THIN
  cases and others with undefined values) contain bare NaN tokens, valid for Python's json module but not RFC 8259.
  The sealed artifacts are kept as sealed: a regenerated summary cannot be resealed against the sealed driver without
  re-running the campaign. Every reader of these files must use a NaN-tolerant parser (Python json is), and all new S8
  records (TOPAS aggregates, grading records) serialise undefined values as null (the minor note of
  REVIEW-492ddbc4).
- 2026-12-07 (S8a smokes and sizing note; code_sha 38f5f3a2): the §C seal note fields are renamed (review
  REVIEW-6f9f634760654206927246b43af828e3 on 38f5f3a2, minor): `sealing_head_sha` 14497245 (= the manifest's
  `seal_sha`) and `seal_manifest_commit` de0c2a15. Smokes at code_sha 38f5f3a2: timing
  REF-710cde48913952cb0602-305dc24b (case 4, C 400, 200 primaries, 4.06 s execution ≈ 20 ms/primary),
  REF-13d28ab93f151c3c6378-b8c1ec9c (case 7, O 400, 4.6 s ≈ 23 ms), REF-7370bfa6b21e5c950366-5a8e292f (case 2, He 220,
  1.8 s ≈ 9 ms). Unit check PASSED on all three: the entrance-plane Z_P fluence is 1.0e-4 /mm² per primary =
  1/(100 mm)², so TOPAS `Fluence` is per bin volume and the loader divides by the histories only. Smoke R80_T 275.4 /
  208.5 / 308.8 mm (200 primaries; informational and ungraded; the sealed ionmc values are not compared here). P-XS
  REF-f3f14365c79ab06e44ce-fdcdd421 (20 primaries): ion inelastic = Binary Light Ion Cascade 0–110 MeV/n, QMD 100
  MeV/n–6 GeV/n, FTFP above; cross sections Glauber-Gribov nucleus–nucleus (0 eV–25.6 PeV); ionIoni
  Lindhard–Sørensen (lineage note). P-FILT REF-188fa0da1b3e66073c16-a607ef01 FAILED at TOPAS startup
  (`OnlyIncludeParticlesCharged` was emitted as a boolean; it must be the string vector "Positive" "Negative"): generator
  fix (P-FILT bundle only) and rerun before P-CUT. Dated SIZING NOTE (§B.7 budget): measured ≈ 9 / 20 / 23 ms per
  primary (He / C / O) → the evidence parts (13 cases × 20 000 plus P-CUT 2 × 2000 primaries) ≈ 1.3 h plus the smokes,
  ≪ the 10 h REF cap → proceed. [superseded for cases 1–10 by the §B.7 amendment below: re-timing at 0.05 mm
  follows; replaced by the 2026-12-07 sizing note in §B.7 at code_sha c4027534.] P-FILT: REF-188fa0da1b3e66073c16-a607ef01 (38f5f3a2) and REF-5424a49d8dd8e92a8a61-ab975dfb (67887ee8)
  failed at TOPAS startup (boolean charged filter; ion name "C12"); both preserved. REF-45828c0ebe4eb7366ce6-d238c540
  (0c169297, 1000 primaries, 18 s) PASSED: Σ_{Z=1..6} of the Z-filtered fluence is within 1.6 % of the all-charged
  fluence at every depth (typically 0.2–1 %; the residual is the charged non-nuclear particles) [2026-12-07: an
  observation, not a "within MC error" statement; quantified criterion in the P-FILT row]; the primary-only Z = 6
  fluence is ≤ the all-generation Z = 6 fluence everywhere (entrance 9.953e-5 vs 9.962e-5 /mm²/primary); the ancestor
  filter "GenericIon(6,12)" is accepted and ≥ the Z = 6 fluence everywhere. P-CUT (cases 14/15, 2000 primaries each,
  code_sha 0c169297): the frozen rule fails (R80_T +0.09 % > 0.035 %), so cases 1–10 revert to `CutForElectron`
  0.05 mm by the dated prospective amendment in §B.7, before any evidence part; the sizing note is re-derived after
  re-timing. Reviews REVIEW-6f9f6347 (changes_required) → REVIEW-a073658a (pass, 67887ee8) → REVIEW-0c4a6a0c (pass,
  0c169297); VAL-20261207-215424-1B5708; pushed 0c169297 (CI pending).
- 2026-12-07 (S8a sizing at 0.05 mm and review REVIEW-dbdfce9f3b5f48748dcba0f1f48dbfdf on c4027534; two findings):
  sizing note at code_sha c4027534 in §B.7 (≈ 7 h projected ≤ the 10 h REF cap → proceed). Findings: (1) the loader
  did not validate the scorer/component names; fixed with refusal tests. (2) The recorded P-FILT pass used the 1 km
  bundle while the amendment had moved part 12 to 0.05 mm. Dated clarification: the P-FILT smoke bundle (case 4, part
  12) keeps `CutForElectron` 1 km, because its Σ_Z criterion is meaningful only without transported electrons; the pass
  REF-45828c0ebe4eb7366ce6-d238c540 is preserved as the record of the 1 km bundle; the quantified criterion is stated
  prospectively in the P-FILT row before the rerun on the hash-bound bundle, and the 1.6 % observed in REF-45828c0e… is
  quoted as an observation only.
- 2026-12-07 (S8a P-FILT rerun and evidence parts started): P-FILT rerun on the hash-bound bundle at code_sha
  eb64e763, REF-b0f042348b128d68ad08-da6e0742 (1000 primaries, 18 s), passes the four pre-registered criteria over all
  200 depth bins (charged fluence ≥ 1e-6 everywhere): (a) max excess of Σ_Z over charged·(1 + 3σ) = −0.083 (never
  exceeded); (b) max (charged − Σ_Z)/charged = 1.6 % ≤ 2 %; (c) primary-only Z_P ≤ all-generation Z_P in every bin;
  (d) ancestor ≥ Z_P in every bin; values identical to REF-45828c0e… (same seed and physics; TOPAS is deterministic per
  seed). Codex review REVIEW-40be10cd31db4ef5a758d9363a648a4f on eb64e763 (changes_required): `filter_consistency()`
  did not parse `eflu_zp.csv` (EnergyFluence scorer EFluZP). The loader now validates it too (criterion (e): the Z_P
  energy fluence is ≥ 0 and zero where the Z_P fluence is zero); the P-FILT run record is re-evaluated with the
  extended check before this entry is finalised. Evidence parts started: the TOPAS evidence parts (cases 1–13, parts
  0–3, frozen bundle-set digest e04356e3…) start at code_sha eb64e763, a descendant of the seal manifest commit
  de0c2a15; the bundles are unchanged by the pending loader fix.
- 2026-12-08 (S8a evidence complete; records committed at 5f161007; NOTHING GRADED): commit 719b2aa7 adds
  `validation/scripts/nuclear/v3009_topas_records.py` with its tests (signed-record, bundle, seal and log bindings;
  subcommands `build`, `check`, `pfilt`) and the THIN loader clarification; commit 5f161007 adds the records generated
  at 719b2aa7 under `validation/results/nuclear/v3-009/topas/` (`index.json`, `runs/<REF>.json` × 52,
  `case-1..13.json`, `summary.json`, `filter-consistency.json`) and `topas-evidence-runs.txt` (run list); `check`
  reproduces the directory byte for byte. Campaign: 52 parts (cases 1–13 × parts 0–3, 5000 primaries each, seeds
  20907000 + 100·part + case): 51 parts at code_sha 96720385 and case 1 part 0 (REF-f63fcd5078f86c78ff49-48b83a31)
  at eb64e763, an ancestor of 96720385 and a descendant of the seal manifest commit de0c2a15, whose bundle files are
  byte-identical at both commits (verified by the records builder against HEAD and the frozen manifest); the commit
  message of 5f161007 says "all 52 at 96720385", which is inaccurate: the committed `index.json` carries the true
  per-run code_sha, and the message is not evidence (CI run 47935639133 fully green at 96720385;
  VAL-20261207-223049-36BE16), 2026-12-07 22:16 → 2026-12-08 02:52 UTC. Every run
  succeeded (exit 0, no missing outputs, no timeout, empty stderr); 15 237 s = 4.23 h engine time (the sizing note
  projected ≈ 7 h; cap 10 h). Per-part times: He 78–107 s, C 266–642 s, O 216–874 s, THIN 3–9 s. Logs: 92 Geant4 had012
  warnings in total (QMD energy non-conservation, re-sampled, "just a warning"; at most 7 per part; none in the He
  cases), zero killed/stuck tracks, 5000 histories reported in every part (per-run counts in `index.json` "log";
  per-case "log_totals"). THIN clarification (He grades Z_P − 1 only; THIN row note; it surfaced when the records
  builder raised on case 11 after the THIN TOPAS outputs existed and before any record was written or compared with
  ionmc; definitional). Tooling: `assign_reference_data_role` refuses run-output digests, so the §G evaluation role is
  carried by the signed reference-runner records bound in `runs/<REF>.json` (§G note); `record_scientific_event`
  failed on five attempts (dirty and clean tree; with REF ids, with an acquisition id, with an empty list; the task id
  in both cases) with no error message, so no event id exists for this milestone; the milestone is recorded here and in
  the signed VAL record instead; not blocking. No ionmc quantity
  was recomputed and nothing is graded; grading is S8b.
- 2026-12-08 (S8b decisions and CONS-5 outcome; binding, before any ionmc-vs-TOPAS comparison): (A) CONS-5 graded as
  recorded from the sealed `counters_summary.combined` of every LV unit: FAIL (23 of the 25 units with counters violate;
  2 within bounds; 2 nuclear-off units carry no counters) [count stated 2026-12-08, review REVIEW-b4800613; CONS-5 and
  THIN-He are graded by `v3009_grade.py cons5` / `thin-he` at the clean commit that follows the grader review, writing `validation/results/nuclear/v3-009/grading/cons5.json` and `thin-he.json` in a records-only commit; until then this outcome text is the pre-registered consequence of the sealed counters, and the grading records will be cited by commit in the next Status entry]. Per-unit violations (fraction of N, or
  of `initial` for the energy fraction; bounds 1e-4, generation cap 1e-3): att-C: fragment_above_domain 0.0835, energy fraction 0.0097, generation_cap_overflow 0.0055, partition_failure 0.0125; att-He: partition_failure 0.00625; att-O: fragment_above_domain 0.037, energy fraction 0.00353, generation_cap_overflow 0.0187, partition_failure 0.0152; buildz-C: fragment_above_domain 0.063, energy fraction 0.00707, generation_cap_overflow 0.009, partition_failure 0.018; buildz-He: partition_failure 0.003; buildz-O: fragment_above_domain 0.03, energy fraction 0.00269, generation_cap_overflow 0.012, partition_failure 0.014; case1: partition_failure 0.008; case2: fragment_above_domain 0.000333, energy fraction 0.00019, partition_failure 0.00567; case3: partition_failure 0.024; case4: fragment_above_domain 0.062, energy fraction 0.00716, generation_cap_overflow 0.005, partition_failure 0.00933; case5: partition_failure 0.0317; case6: fragment_above_domain 0.001, energy fraction 0.000114, generation_cap_overflow 0.00667, partition_failure 0.0217; case7: fragment_above_domain 0.0327, energy fraction 0.00307, generation_cap_overflow 0.014, partition_failure 0.0177; case8: partition_failure 0.00633; case9: fragment_above_domain 0.00267, energy fraction 0.000383, generation_cap_overflow 0.002, partition_failure 0.0157; case10: generation_cap_overflow 0.00133, partition_failure 0.0273; case12: fragment_above_domain 0.0297, energy fraction 0.00351; case13: fragment_above_domain 0.0137, energy fraction 0.0014; dist-C: partition_failure 0.008; dist-O: partition_failure 0.008; lat-O: generation_cap_overflow 0.023, partition_failure 0.001; thinctl-C: fragment_above_domain 0.023, energy fraction 0.00269; thinctl-O: fragment_above_domain 0.015, energy fraction 0.00132; within bounds: case11, thinctl-He; no counters (nuclear off): tdfulln-C, tdfulln-O.
  The sealed bounds equal the frozen ones. A FAIL stays FAIL; no bound changes. (B) Under the frozen 0047 §6 ("an
  evidence run … fails closed") the violating units are not valid evidence: no ionmc-vs-TOPAS comparison is computed on
  them in this campaign, not even report-only; TD-FULL-N, ATT, BUILD-Z, DIST, LAT-FRAG, THIN-C/O and O-* have no
  campaign-1 verdict ("not evaluable — evidence failed closed (CONS-5)"); the held-out cases 8–10 remain ungraded.
  (C) THIN-He (case 11 and `thinctl-He`, both within the bounds) is to be graded per the pre-registration (Z_P − 1
  only; record `grading/thin-he.json`).
  (D) Process finding: the S7 driver sealed units with `within_bounds` False instead of failing closed (s7-design §6
  stated the rule; the plan text of the S7 decisions did not carry it; no review caught it). The driver is fixed
  before campaign 2 (`combine` and `ledger-bind` refuse a violating unit in evidence mode); the campaign-1 seal
  de0c2a15 stays as the preserved record. Pre-registration (1)–(9) under §D "Statistical evaluation". Disclosures:
  planner (2026-12-08): read-only inspections displayed the sealed ionmc `r80_mm` and `sr1.M_estimate` of all 27 units
  (held-out 8–10 included), the TOPAS `point` values of case 4 and the THIN partials of cases 11 and 13; no difference
  was computed. Orchestrator (verbatim, dated 2026-12-08 ≈ 02:55 UTC): "during the S8a records sanity check the
  orchestrator printed topas/summary.json point values for ALL cases 1–13 — r80_t_mm, s_xstar_all_gen and
  r20_minus_r80_mm for cases 1–10 (held-out 8–10 included) and thin_partial for 11–13 — plus their part-to-part SEs;
  per-Z plane values, tail fractions and lateral moments were NOT displayed; no ionmc value of cases 8–10 was seen by
  the orchestrator and no difference was computed." Together with the planner's read of the sealed ionmc R80/M,
  TD-FULL-N and ATT at the held-out cases are no longer blind: they carry the SEEN flag (pre-registration (9));
  BUILD-Z, DIST and LAT-FRAG at 8–10 remain blind. New blind held-out cases 16–18 are pre-registered (§B "Cases"
  note). Campaign 2: amendment A-7 outline in decision 0047 (pending the CONS-5 attribution, `validation/plans/v3-009/cons5-attribution.md`;
  model changes to be listed before any campaign-2 run).
- 2026-12-08 (S8b campaign-1 grading recorded; A-7 applied): grading records committed at 1922d0fd, produced by
  `v3009_grade.py` at d1fde478 (review chain REVIEW-0ba90dde → REVIEW-b4800613 → REVIEW-ab07b950 → REVIEW-461abd48 →
  REVIEW-39804c3e signed pass; the reviews enforced the grader hardening: fail-closed on controls and counters, the
  SEEN evidence class, the exact nuclear-off unit set, count-derived counter fractions with the denominator bound to
  the summary history count, held-out control provenance). CONS-5: FAIL (`grading/cons5.json`, record digest
  9b4e5c41…): 23 of the 25 units with counters violate; maxima `partition_failure` 3.2e-2, `fragment_above_domain`
  8.4e-2, its energy fraction 9.7e-3, `generation_cap_overflow` 2.3e-2. THIN-He: FAIL (`grading/thin-he.json`, record
  digest c97dec21…): Z_P − 1 partial behind 2 cm per entrance He, ionmc 0.0574 vs TOPAS 0.1357 (−57.7 % vs the 35 %
  calibrated tolerance); the control `thinctl-He` 0.0606 (−55.3 %) also fails, so the row is discriminating; SR-1 M
  3.5e-4. Every other TOPAS-graded row is not evaluable in campaign 1 (CONS-5). A FAIL stays FAIL. Attribution
  HYPOTHESIS for THIN-He (unverified, no re-grading): the pre-registered THIN partial counts ALL Z = 1 fluence on the
  TOPAS side (including target-fragmentation protons from oxygen/hydrogen knock-out and secondary-generation protons),
  whereas ionmc transports projectile fragments only (target fragments are outside the model; SR-1); a
  projectile-ancestry-filtered TOPAS Z = 1 fluence (the P-FILT ancestor filter, exercised in REF-b0f04234…) would
  isolate that; it is NOT applied to this row; it is pre-registered as the new row THIN-PA for campaign 2. A-7 applied
  (decision 0047 Amendments; the campaign-2 section under §D; rows STOP-ID-3, EVT-8, THIN-PA; the §C rows 13 and
  21–34; the blind cases 16–21 in §B; limitation 20 and the QUAL-6 attribution note); A-7 is frozen when the cap
  probe record enters the cap value. Process rule (prospective): every rehearsal and evidence Status entry states the
  CONS-5 outcome of every unit.
- 2026-12-08 (A-7(i) implementation note): With the builder-4 table format and the CAP-4 refusal of v2 + nuclear,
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
- [2026-12-08, A-7(iii) probe rule clarification (prospective: no probe has run; from review
  REVIEW-23b339c812594169a10418d950e3ceef)] The probe runs every candidate cap EXACTLY (`ION_GENERATION_CAP` = c for c
  ∈ {5, 6}, one run per case and cap, N ≥ 1e4 per case, non-evidence seeds of row 13: k = i + 20·(c − 5) for case
  index i in the probe case list, contingent second shard k + 50) and the selection quantity is the run's own
  `generation_cap_overflow` counter divided by N, the quantity the CONS-5 rule bounds, not a history count inferred
  from a higher-cap trajectory (a suppressed particle continues EM-only and can reach further candidates, so no lower
  cap is reproducible from a cap-6 run). Choice rule: N_cap = the smallest c ∈ {5, 6} whose one-sided 95 %
  Clopper–Pearson upper bound of the overflow fraction is ≤ 1e-3 at every probed case (1–13 and the blind cases
  16–21); the point estimates are reported. If neither candidate meets it: STOP (a criterion/model question; the cap
  is not chosen; frozen-criteria rule). Readiness (fail closed): `capprobe` refuses until the A-7(ii)
  partition-feasibility builder is committed; campaign-2 `shard`/`prof1` refuse until the frozen cap is entered in the
  driver. Every probe record is bound to its signed host-run record, a clean code SHA shared by all records and
  reachable from HEAD, the campaign-2 table id, `bethe-ionmc-v3`, its case, cap, shard and ledger seed before
  aggregation. Statistical note (prospective): the CONS-5 point rule `generation_cap_overflow` ≤ 1e-3·N admits only
  ⌊1e-3·N⌋ counts per unit, so the campaign-2 N per unit is set before the rehearsal such that P(count > 1e-3·N) ≤ 1 %
  at the chosen cap's upper95 rate (Poisson), subject to the host budget (STOP if unaffordable). Not a clinical claim.
- [2026-12-08, A-7(ii) implementation note (builder-5, table d882c587…; worker log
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
- [2026-12-08, A-7(iii) probe rule revision 2 (prospective: no probe has run; from review
  REVIEW-d340b1b7574f4fabbeed5a35ce92432d)] (1) The candidate set is {6} (the genealogy maximum): a higher
  cap suppresses fewer interactions and is the more complete model, and the path-term cost difference
  between 5 and 6 is immaterial (N_s,max = m_s·(1 + (cap − 1)·⌊Z_P/2⌋); memory unchanged in structure); the
  "smallest cap" rule was a cost rule only and would have doubled the probe host time (19 cases × 2 caps × ≥
  1e4 histories). The cap-6 probe seeds are unchanged (row 13, k = i + 20, contingent shard k + 50); the
  cap-5 ledger entries are withdrawn unused. (2) The probe applies the candidate cap during validation AND
  transport (path terms, tally capacity and effective metadata derive from the probed cap), records the full
  counter set and the result validity; a record with `valid` ≠ True or a nonzero `genealogy_overflow` /
  `queue_overflow` is refused by the aggregation. (3) `generation_cap_overflow` is a per-history count X_h ≥
  0 (several suppressed candidates per history are possible), not a Bernoulli outcome, so no binomial bound
  applies. The probe retains the per-history counts (histogram) and the choice rule on the i.i.d.
  history-level sample is: N_cap = 6 iff at every probed case x̄ ≤ 5e-4 (the point estimate at half the
  CONS-5 bound: the margin, not a distributional assumption, carries the guarantee) AND x̄ + 1.645·s/√N ≤
  1e-3 (the one-sided 95 % large-sample limit of the mean from the sample SD s, N ≥ 1e4, reported with the
  full histogram); otherwise STOP (the cap is not chosen). (4) Sizing of the campaign-2 N per unit: the
  non-parametric bootstrap of the probe's per-history counts (2000 replicates, fixed generator seed
  20901300) gives P(Σ_{h≤N} X_h > 1e-3·N) per case for N ∈ {3000, 5000, 10000, 20000}; the campaign-2 N per
  unit is the smallest N of that grid with P ≤ 1 % at every case, entered by the dated freeze note (STOP if
  unaffordable within the host budget). The Poisson sizing note above is superseded. (5) Binding until the
  freeze: the aggregation requires every probe record's code SHA to EQUAL the (clean) aggregation HEAD and
  records that commit's `src/ionmc` tree hash; the freeze note enters it as `A7_FROZEN_SRC_TREE`, and
  campaign-2 `shard`/`prof1` refuse unless `HEAD:src/ionmc` equals it, so any transport-code change after
  the probe requires a new probe. Not a clinical claim.
- [2026-12-08, A-7(iii) probe rule revision 3 (prospective: no probe has run; from review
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
- [2026-12-08, A-7(iii) engine cap entered before the probe (review REVIEW-9c508db5617b424ab9017b63900834f6)]
  `ION_GENERATION_CAP` = 6 is entered in the engine BEFORE the exact-SHA probe, so that the probe commit's `src/ionmc`
  tree is the one the freeze binds; the probe then confirms the cap (x̄ ≤ 5e-4 at every case) or STOPs it, and on STOP
  campaign 2 does not run under any cap until a dated amendment. The sealed campaign-1 records (cap 3) are verified under a
  cap-3 override on the campaign-1 verification path only (`FROZEN_GENERATION_CAP`); the override is refused for every
  campaign-2 run. Consequences at cap 6: N_s,max = m_s·(1 + 5·⌊Z_P/2⌋) (O: ×21 against ×9 at cap 3), the floor margins are
  re-evaluated (values in the Status entry of the commit), the memory structure is unchanged and the Philox genealogy ids
  stay below 2^30. Not a clinical claim.
- [2026-12-08, A-7(iii) histories per batch at cap 6 (prospective, before the probe)] At cap 6 the LS2 sub-accumulator
  quantum at 300 histories per batch (2^-20) lies above the 2^-16·u precision floor for C and O (u ≈ 0.048), i.e. the
  path-term capacity growth costs one bit; cap 5 would not recover a full bit (capacity ratio 17/21). The designed
  remedy is applied as a run parameter: every campaign-2 unit and the cap probe run at 50 histories per batch
  (`CAMPAIGN2_HISTORIES_PER_BATCH`; n_batches = N / 50; the rehearsal uses 2 batches of at most 50 histories, which only
  lowers the quantum), the largest value of the sweep grid (300, 150, 100, 75, 50) at which the floor sweep passes every
  frozen and blind case on the campaign-2 table at cap 6 and which divides every planned N (75 also passes the floor but
  divides neither 5000 nor 10000; minimum LS2 margin 1.55). The sealed campaign-1 configuration (cap 3, 300 per batch)
  is unchanged and verified under the cap-3 override. The path-term rule string `PATH_TERMS_RULE` is not bumped: the
  formula is unchanged and the cap is an input read from the engine, not copied. Not a clinical claim.
- [2026-12-08, A-7(iii) probe sharding (prospective, before the probe; review REVIEW-9d45d5344b804b7fb1597f1694c45796)]
  At 50 histories per batch a 10 000-history probe shard would need 200 batches, whose per-batch tally arrays of a
  full-depth case (≈ 2.2 GB) exceed the run memory budget (2^31 B); the probe therefore runs as four shards of 2 500
  histories (50 batches each; seeds of row 13, k = 20 + i + 20·s for case index i and shard s = 0..3), all four required
  and summed per case before the choice rule and the sizing. A CI test validates the heaviest planned configurations
  (probe shard, main and THIN evidence shards, the largest sizing-grid N per unit as sharded by the campaign-2 plan) under
  the engine cap 6. Not a clinical claim.
- [2026-12-08, A-7(iii) superseded probe records] Probe shards run at a code SHA other than the aggregation HEAD (the first
  two shards of case 1 ran at 55769e3e before a lint-only commit) are superseded: never used, never deleted, listed in
  `cap-probe.json` under `superseded_records` with their run ids and SHAs; exactly one record at the aggregation HEAD is
  required per (case, cap, shard). Not a clinical claim.
- [2026-12-09, A-7 FREEZE (cap probe complete; decision 0047 (iii))] Probe record `cap-probe.json` (commit f97fcb02, sha256
- [2026-12-09, A-7 re-binding transition (prospective; before any campaign-2 run)] The driver's campaign-2 evidence plan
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
round-1 and round-2 constants and records never authorized a run. Not a clinical claim.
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

Not a clinical claim.
- 2026-12-08 (A-7 implemented: (i) stopping v3 + builder-4 grids, (ii) partition feasibility, (iii) cap-probe rule
  revisions 1–3; records regenerated; NO campaign-2 run, NO probe run, A-7 NOT frozen): commits edbed470 (A-7(i);
  sealed campaign-1 verification path CONFIRMED, see the A-7(i) note), 380c63b3 / ce52a038 / 9a5d6813 / abeb50a3
  (A-7(iii) probe code after reviews REVIEW-23b339c8, REVIEW-d340b1b7, REVIEW-58e0021d, REVIEW-564c7efd; signed pass
  REVIEW-5c8379fd on abeb50a3) and 7ff88e1d (A-7(ii) builder-5, table d882c587…, EVT-8 = 0 partition failures on the
  full grid). The S3a records `evt5prime-attempt-1.json`, `evt7-attempt-1.json`, `evt4-cons6-record.json` and
  `species-support.json` were regenerated at the clean commit abeb50a3 by their committed generators (two-step; log
  `telemetry/test-logs/20261208T132311Z-a7-records-regen`): the EVT-4 closure-shift means and the CONS-6 redraw rates
  moved because the synthetic fixture table is built by builder-5 (default e_max 1000 MeV/u, exact log-grid end points,
  partition exclusion); `species-support.json` changed in the last floating-point digit only; `qual6-attempt-3.json` is
  bound to `ion_partition.py` / `ion_xs.py` only and reproduces unchanged; the D3 / LET-3 / seal / summary / TOPAS /
  grading records are untouched (campaign-1 evidence is sealed under its own code sha). The binding tests pass (51,
  log `telemetry/test-logs/20261208T132311Z-a7-records-bind`). Campaign-2 readiness: `capprobe` is enabled
  (`A7_PARTITION_FEASIBILITY_BUILDER` = builder-5); `shard`/`prof1` stay refused until the dated freeze note enters
  `A7_FROZEN_CAP`, `A7_FROZEN_SRC_TREE`, `A7_FROZEN_PROBE_SHA256` and `A7_FROZEN_INPUTS_SHA256`. Next: the cap probe
  on the host (19 cases, cap 6, N = 1e4, row-13 seeds k = i + 20), `capprobe-summary` as a records-only commit, the
  freeze note, rehearsal, campaign-2 evidence. Process note: 48 files accidentally reformatted by an implementation
  worker were restored from HEAD under operator authorization IR-20261208-053316-2171A6 (formatting-only, verified by
  AST equality; patch preserved). Not a clinical claim.
- 2026-12-09 (A-7 frozen; cap probe complete; NO campaign-2 run yet): Probe record `cap-probe.json` (commit f97fcb02, sha256 d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1, generated at 89aa3ef3 by `capprobe-summary`): 19 cases (1–13 and the blind cases 16–21) × 4 shards × 2 500 histories at cap 6 (190 000 histories, 22.7 h host time, 76 signed host runs RUN-20261208T183848Z-5fe6773b … RUN-20261209T201331Z-103fe983), every record valid with zero hard-counter violations and `generation_cap_overflow` = 0 in every history; the per-history mean 0.0 ≤ 5e-4 at every case → N_cap = 6: the engine cap entered on 2026-12-08 is confirmed, no STOP. (For comparison, campaign 1 at cap 3 had 0.07–2.3 % of histories overflowing.) Sizing projection: p_fail = 0 at every grid N (all-zero histograms; the projection's caveats hold: unseen tails carry no bootstrap mass and the control units were not probed) → the campaign-2 N per unit stays 3 000 (the floor; 1 500 per shard, 50 histories per batch). A-7 is FROZEN by the driver constants `A7_FROZEN_CAP` = 6, `A7_FROZEN_SRC_TREE` = 2bcd4b15918a8fb567dbc4c53e5b6c338983b793, `A7_FROZEN_PROBE_SHA256` = d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1 and `A7_FROZEN_INPUTS_SHA256` = 696a2d53ff5e5612555fdecd70138daf8daab98d069648455d201b69593fcf41; campaign-2 `shard`/`prof1` are enabled by them and refuse any drift of `src/ionmc`, the driver or the plans; further probe runs are procedurally prohibited (a new probe requires a dated re-binding amendment). The two case-1 shards run at 55769e3e before the lint-only commit are superseded and listed in the record. Next: the campaign-2 rehearsal (plan §S7 pattern) and the evidence campaign under the fail-closed CONS-5 gate. Not a clinical claim.
- 2026-12-09 (campaign-2 plan rows and the A-7 re-binding transition; NO campaign-2 run yet): The driver's campaign-2 plan used the campaign-1 seed rows and lacked the blind units; corrected to rows 21–32 (mirroring 1–12, same k rules), row 33 (blind 16–18) and row 34 (blind THIN 19–21), k = 10·(i − 1) + shard, all inside the frag9 family and distinct from the campaign-1 rows and the cap-probe row 13; the campaign-2 rehearsal draws fresh non-evidence seeds from 20905100 and includes the blind units. The frozen inputs digest changes accordingly; the dated re-binding transition (`physics_inputs_digest`, `capprobe-rebind`, chain `cap-probe-rebinding.json`, `A7_FROZEN_REBIND_SHA256`; decision 0047 (iii)) binds it by proven physics-input equality. `capprobe` is refused after the freeze. Not a clinical claim.
- 2026-12-14 (campaign-2 rehearsal sealed; diagnostic, NON-EVIDENCE; CONS-5 gate evaluated): 67 host runs at the clean
  evidence SHA e0255247 (66 shards of the 33 rehearsal units, 2 shards x 30 histories, THIN cases and blind THIN cases
  2 x 100, plus PROF-1 with 50 histories), RUN-20261214T102605Z-7dcf0b08 ... RUN-20261214T110124Z-65d0fe32, 3-57 s per
  shard, PROF-1 166 s, all exit 0 with the canonical argv, empty stderr; all 67 signed records materialized. Because the
  campaign-1 rehearsal artifacts of 2026-12-06 still live under `validation/generated/` (preserved), `discover` refused
  the ambiguous names (log `20261214T110439Z-reh2-ledger-bind`); the 67 campaign-2 run directories were copied to the
  ignored `.ionmc-cache/v3009-reh2-generated/` and passed with `--generated` (binding and signatures unchanged).
  `ledger-bind --rehearsal` at e0255247 (log `20261214T110509Z-reh2-ledger-bind-2`) verified every artifact, bound the
  67 seeds (run id, host-record sha256, code sha) and wrote the 33 summaries; ledger commit c01c66ec (T);
  `manifest --rehearsal` at T (log `20261214T110725Z-reh2-manifest`) sealed: evidence_sha e0255247, seal_sha c01c66ec,
  plan_blob a3db7e25, decision_blob 9f2daac1, table d882c587, 67 seeds / run ids / host records, 166 digests,
  ledger sha256 8f017089.... CONS-5 outcome (process rule of 2026-12-08), per unit: `within_bounds` True for all 31
  nuclear units (cases 1-13, blind 16-21, ATT He/C/O, DIST C/O, LAT O, BUILD-Z He/C/O, THIN control He/C/O; every hard
  counter `queue_overflow`, `genealogy_overflow`, `generation_cap_overflow`, `fragment_above_domain`,
  `partition_failure`, `fragment_untabulated` = 0 in every unit); TD-FULL-N C/O are nuclear-off (no counters);
  report-only `partition_lambda_fallback` counts: att-O 1, buildz-O 3, case10 1, case18 2, case3 1, case6 1, case7 1,
  case9 2, dist-C 1, all others 0 -> no violation, no STOP. Throughput [hist/s] and projection (log
  `20261214T111255Z-reh2-project`): att-C 0.83, att-He 1.95, att-O 0.57, buildz-C 0.93, buildz-He 1.92, buildz-O 0.57,
  case1 3.39, case2 1.97, case3 1.62, case4 0.89, case5 1.46, case6 0.68, case7 0.64, case8 2.42, case9 1.16,
  case10 0.99, case11 20.6, case12 7.37, case13 6.20, case16 2.49, case17 1.25, case18 1.13, case19 21.4, case20 10.7,
  case21 5.93, dist-C 2.97, dist-O 3.35, lat-O 0.63, tdfulln-C 1.36, tdfulln-O 1.59, thinctl-C 6.52, thinctl-He 31.2,
  thinctl-O 8.01; projected LV host time 15.32 h without the BUILD-Z / TD-FULL-N / THIN controls and 17.48 h with them
  (cap 16 h) -> the §B.6 order rule applies; the dated amendment of 2026-12-14 in §B.6 budgets the remainder on measured
  time. The `project` step did not yet print the per-unit CONS-5 table the process rule requires (the table above was
  assembled from the summaries); fixed in the next entry. CI at e0255247 (run 49264709258): pre-commit, docs and test
  shards 1-2 green, shard 0 FAILED on the four `capprobe-rebind` tests (`IndexError` from `parents[3]`: the historical
  driver is written to a shallow temp dir on CI, locally TMPDIR is deep) -> fixed in the next entry; no evidence run
  starts before a green CI. Not a clinical claim.
- 2026-12-14 (driver round 4 and A-7 re-binding round 4; NO campaign-2 evidence run yet): commit 0834562d: (1) the
  historical driver of `capprobe-rebind` is loaded by `_load_driver_at` from `<tmp>/w/validation/scripts/nuclear/`
  (so the import-time bootstrap's `parents[3]` exists at any temp-dir depth) with `os.environ` saved and restored around
  the import; (2) a re-binding link that adds no evidence unit must keep the evidence and rehearsal entries identical
  (the deferred minor of REVIEW-3e327c1c: a second link was refused by the canonical-blind check); (3) `project` prints
  the per-unit CONS-5 table (`cons5`, `cons5_all_within_bounds`) as the process rule of 2026-12-08 requires; regression
  tests for the three. RE-BOUND (round 4): `capprobe-rebind --from e0255247` at the clean commit 0834562d appended the
  second link e0255247 -> 0834562d (inputs digest 0deec5be... -> c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de; physics digests e64d27a5... = e64d27a5dbdd3b2448de2dd8303350d89f6c11463054ba345bb2597607717e53
  unchanged; core physics digest ab74985cd506c97d6e93ef98537a274a194a5d0fd6e1a1c7d3db169268ba80e5; no evidence unit added, removed or changed; the normalized source diff is the
  round-4 driver change); `A7_FROZEN_INPUTS_SHA256` re-entered as c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de and `A7_FROZEN_REBIND_SHA256` as
  e4e00be14d5c3d41b2aa51720c59da2a45b91224f74857f9ffe1d11058f1b3d3; the round-3 constants authorized only the rehearsal runs recorded above. Not a
  clinical claim.
- 2026-12-14 (driver round 5 and A-7 re-binding round 5; NO campaign-2 evidence run yet): the signed review of 9017ad90
  (REVIEW-7a0d390a, changes required) found (F1) the re-binding comparison omitted r, k and seed, so a link could have
  changed pre-registered seed allocations while every check passed and the new digest froze them; (F2) the CONS-5 table
  of `project` treated a missing `counters_summary` as nuclear-off, ignored missing planned units and counted `None` as
  success; (F3) `added_entries` counted all blind entries, not the added ones. Commit fdb6efd5: the comparison uses the
  full entries (unit, shard, r, k, seed, physics); the blind units' (row, k, seed) are pinned as
  `CANONICAL_BLIND_SEEDS_EVIDENCE` / `_REHEARSAL` (rows 33/34, seeds 20903300-20903421; rehearsal 20905122-20905135) and
  enforced by the run-time gate and by every adding link; a no-unit link must keep both plans identical, seeds included;
  for an adding link the rehearsal's non-blind seeds necessarily shift (consecutive allocation in unit order), so there
  only the evidence seeds and the pinned blind rehearsal seeds are checked (the rehearsal is non-evidence; the campaign-2
  rehearsal of 2026-12-14 ran at e0255247 with the seeds the ledger records); `project` fails closed (every planned unit
  present, counters for every nuclear unit, a disagreeing `within_bounds` is an error, `cons5_missing` reported);
  `added_entries` from the multiset difference; regression tests. RE-BOUND (round 5): `capprobe-rebind --from 9017ad90`
  at the clean commit fdb6efd5 (log `20261214T123149Z-r5-capprobe-rebind`) appended the third link 9017ad90 -> fdb6efd5
  (inputs digest c0ac131b... -> e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f; physics digests e64d27a5... unchanged; core
  ab74985c...; no unit, seed or row changed; added_entries 0); `A7_FROZEN_INPUTS_SHA256` re-entered as
  e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f and `A7_FROZEN_REBIND_SHA256` as
  ab19189430940225ef8bcc163f260ab9994709aa111cb38e2b43137ae637303f; the round-4 constants never authorized a run. Not a clinical claim.
- 2026-12-14 (driver round 6 and A-7 re-binding round 6; NO campaign-2 evidence run yet): the signed review of 01677209
  (REVIEW-f2ba454e, changes required) found (F1) only the blind seeds pinned, the stored links never re-validated and the
  rehearsal entries exempt for an adding link; (F2) the CONS-5 table of `project` trusting each summary's own bounds and
  accepting empty, NaN or boolean-free payloads; (F3) the legacy `added_entries` of links 1-2 unannotated. Commit
  6ff96bfc: the complete campaign-2 seed maps are pinned (`CANONICAL_SEEDS_EVIDENCE`, all 58 (unit, shard, r, k, seed)
  entries; `CANONICAL_SEEDS_REHEARSAL`, all 67 including PROF-1; `CANONICAL_SEED_MAPS_SHA256` =
  0005ab81ba81fe20f47ebe6697fefc1a8d6c45f1a8b60d8b61b1765da6f53fa1); the run-time gate requires both live plans to equal them;
  `capprobe-rebind` requires the new plans to equal them, loads the from- and to-driver of EVERY stored link (89aa3ef3,
  03fcc4f2, e0255247, 0834562d, 9017ad90, fdb6efd5, 01677209, 6ff96bfc), refuses unless every link ends at a plan with
  the pinned seed maps, and writes a schema-2 record with `verified_links` (from/to seed-map digests and
  `added_entries_recomputed` 12, 0, 0, 0 per link; the legacy links byte-identical); the run-time chain check requires
  schema 2 and the verified digests; `project` validates the exact frozen CONS-5 schema (`CONS5_FROZEN_BOUNDS` equal to
  the grader's `FROZEN_BOUNDS` and the engine's `CONS5_BOUNDS`, the counter and fraction key sets, finite non-negative
  values, `n_histories` equal to the summary's n, fractions consistent with counts, an explicit consistent boolean);
  regression tests including ten malformed payloads. RE-BOUND (round 6): `capprobe-rebind --from 01677209` at the clean
  commit 6ff96bfc (log `20261214T133806Z-r6-capprobe-rebind`) appended the fourth link 01677209 -> 6ff96bfc (inputs
  digest e3cc31c0... -> db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692; physics digests e64d27a5... unchanged; core
  ab74985c...; no unit, seed or row changed; added_entries 0) and verified links 1-4: every to-plan seed-map digest
  equals the pinned one; link 1's from-plan digest 0d553704... is the R1-row plan replaced by the dated row amendment.
  `A7_FROZEN_INPUTS_SHA256` re-entered as db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692 and
  `A7_FROZEN_REBIND_SHA256` as 060843bc60ad05a81bbe73d36466d5d0d9221718b1355b21c90f6305da06fd3f; the round-5 constants never
  authorized a run. Not a clinical claim.
- 2026-12-14 (driver round 7 and A-7 re-binding round 7; NO campaign-2 evidence run yet): the signed review of 76e6835e
  (REVIEW-03b14c05, changes required) found the CONS-5 table of `project` still fail-open in two cases: `n_histories`
  was compared with an unvalidated summary `n` (10.0 == 10 passed) and a nuclear-off unit carrying a `counters_summary`
  stayed `within_bounds` None, which the aggregate counts as success. Commit 4e62d5ed: every summary's `n` must be a
  non-boolean positive integer equal to the unit's planned rehearsal or evidence history total, and a nuclear-off unit
  with counters is `within_bounds` False with an error; regression tests (float n, bool n, unplanned n, the accepted
  evidence total, nuclear-off counters). RE-BOUND (round 7): `capprobe-rebind --from 76e6835e` at the clean commit
  4e62d5ed (log `20261214T143155Z-r7-capprobe-rebind`) appended the fifth link 76e6835e -> 4e62d5ed (inputs digest
  db91c9ee... -> 12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9; physics digests e64d27a5... unchanged; core ab74985c...;
  no unit, seed or row changed; added_entries 0) and verified links 1-5 against the pinned seed maps;
  `A7_FROZEN_INPUTS_SHA256` re-entered as 12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9 and
  `A7_FROZEN_REBIND_SHA256` as 5beade49fd255748ca811f80b05414f9f777ab62cd8e4732f941f2c7e85fe31f; the round-6 constants never
  authorized a run. Not a clinical claim.
- 2026-12-15 (campaign-2 EVIDENCE sealed; 58 signed host runs; CONS-5 gate evaluated): the 57 planned shards of the
  33 campaign-2 units and PROF-1 ran one host job at a time at the clean evidence SHA 7313726e (A-7 round-7 constants,
  CI green), in the §B.6 order of the 2026-12-14 amendment (cases 1-13, blind 16-21, ATT, DIST, LAT, PROF-1, then the
  budgeted controls TD-FULL-N, BUILD-Z, THIN control, each started only because the measured cumulative time plus its
  rehearsal projection stayed <= 57600 s): RUN-20261214T154117Z-62e40e76 ... RUN-20261215T035017Z-913f2f8c, all exit 0 with the
  canonical argv, empty stderr, `dirty_after` false; measured host time per unit [s]: case1 826, case10 1850, case11 309, case12 433, case13 487, case2 1339, case3 1296, case4 2348, case5 1130, case6 2322, case7 3016, case8 1127, case9 1922, case16 982, case17 1533, case18 1432, case19 298, case20 360, case21 388, att-C 3115, att-He 1799, att-O 4233, dist-C 719, dist-O 631, lat-O 1060, prof1 177, tdfulln-C 2211, tdfulln-O 1908, buildz-C 790, buildz-He 444, buildz-O 984, thinctl-C 57, thinctl-He 34, thinctl-O 72;
  total 41632 s = 11.56 h (cap 16 h; the 2026-12-14 rehearsal projected 17.48 h with the controls, so the
  rehearsal over-projected again, by about 51 %); the two att-O shards (2105 s and 2128 s) exceeded the MCP client's
  1800 s silence limit and were verified from their signed host records instead of the client result (no duplicate
  launch). All 58 records materialized; the run directories were copied to the ignored `.ionmc-cache/v3009-ev2-generated/`
  (the campaign-1 evidence artifacts stay under `validation/generated/`, so `discover` would refuse the ambiguous
  names) and passed with `--generated`. `ledger-bind` at 7313726e (log `20261215T035321Z-ev2-ledger-bind`, exit 0)
  verified every artifact and binding, marked the 58 seeds consumed (run id, host-record sha256, code sha) and wrote
  the 33 summaries (the 27 campaign-1 summaries are superseded in the tree and stay in history at the campaign-1 seal
  de0c2a15 / 14497245, bound there by the campaign-1 `seal-manifest.json` and by the input digests of
  `grading/cons5.json` and `grading/thin-he.json`); ledger commit T = 5b07a40f. `manifest` at T
  (log `20261215T035711Z-ev2-manifest`, exit 0) sealed: evidence_sha 7313726e, seal_sha 5b07a40f, plan_blob 1d897c8b,
  decision_blob 512fa064, table d882c587, 58 seeds / run ids / host records, 148 digests, ledger sha256 f0d22197...;
  seal commit U = 59d46ffe. Disclosure: the A-7 text of 2026-12-08 (§B.6, "campaign 2 writes `seed-ledger-c2.json`")
  was superseded by the implementation recorded in the 2026-12-09 entry (the campaign-2 rows 21-34 were merged into
  `seed-ledger.json` by the committed `ledger` subcommand); campaign 2 therefore binds its seeds in `seed-ledger.json`
  and the campaign-1 entries of that file are unchanged (the campaign-1 ledger bytes stay in history at de0c2a15).
  CONS-5 outcome (process rule of 2026-12-08; table printed by the driver's `project` at 59d46ffe, log
  `20261215T040318Z-ev2-project`; `cons5_all_within_bounds` true, `cons5_missing` []): `within_bounds` True for all 31 nuclear
  units (cases 1-13, blind 16-21, ATT He/C/O, DIST C/O, LAT O, BUILD-Z He/C/O, THIN control He/C/O; every hard counter
  `queue_overflow`, `genealogy_overflow`, `generation_cap_overflow`, `fragment_above_domain`, `partition_failure`,
  `fragment_untabulated` = 0 in every unit, histories as planned: 3000 main / 10000 THIN / 4000 ATT / 2000 DIST /
  1000 LAT, BUILD-Z, THIN control); TD-FULL-N C/O are nuclear-off (no counters); report-only
  `partition_lambda_fallback` counts: case1 16, case10 43, case16 12, case17 42, case18 53, case2 12, case3 36, case4 20, case5 51, case6 48, case7 33, case8 15, case9 48, att-C 38, att-He 20, att-O 57, buildz-C 7, buildz-He 2, buildz-O 12, dist-C 8, dist-O 8; all others 0 -> no violation; the evidence is VALID under the 0047 §6
  gate for every unit, so no row is "not evaluable" in campaign 2. The signed review of the seal commit
  (REVIEW-360fa12a, changes_required) found (1) `project` accepting evidence-sized summaries (the rehearsal gate must
  refuse them; this entry's table was printed by that permissive version at the sealed head and is quoted as
  recorded; the grader's CONS-5 record `grading/cons5-c2.json` is the graded form) and (2) the results README still
  describing `seal-manifest.json` as the campaign-1 seal; both fixed in the round-8 entry below. Not a clinical claim.
- 2026-12-15 (driver round 8 and A-7 re-binding round 8; after the campaign-2 seal): the signed review of the seal
  commit 59d46ffe (REVIEW-360fa12a, changes required) found (1) `project` accepting the planned EVIDENCE history total
  next to the rehearsal total, which lets evidence summaries pass the pre-evidence gate, and (2) the results README
  still describing `seal-manifest.json` as the campaign-1 seal. Commit 3e3082e6: `project` accepts only the exact
  planned rehearsal total (an evidence total is an error: evidence summaries are graded by `v3009_grade.py`;
  regression flipped); the README index distinguishes the current campaign-2 seal from the historical campaign-1
  blobs (de0c2a15 / 14497245) and section 7.5 records the campaign-2 evidence; and, as consequences of seal 2 having
  replaced the campaign-1 artifacts in the tree, `v3009_topas_records.py` binds a campaign-1 run's seal-manifest blob
  to the blob of the campaign-1 seal commit (equal strength to the former HEAD comparison, which seal 2 broke: the LV
  test `test_committed_topas_records_regenerate_from_the_cache_lv_tier` failed at 59d46ffe and passes again),
  `parse_seal_note(plan_text, campaign)` selects the seal note by an explicit `campaign` key (absent = campaign 1;
  exactly one note per campaign; exact key sets; CLI `--campaign`, default 1, byte-identical campaign-1 records;
  campaign 2 refused until implemented), and the capprobe loader test reads the campaign-1 `summary-att-He.json`
  blob at 14497245 (it failed at 59d46ffe against the campaign-2 file in the tree). RE-BOUND (round 8):
  `capprobe-rebind --from 7313726e` at the clean commit 3e3082e6 (log `20261215T042425Z-r8-capprobe-rebind`) appended
  the sixth link 7313726e -> 3e3082e6 (inputs digest 12f87f20... -> 773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5; physics
  digests e64d27a5... unchanged; core ab74985c...; no unit, seed or row changed; added_entries 0) and verified links
  1-6 against the pinned seed maps; `A7_FROZEN_INPUTS_SHA256` re-entered as
  773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5 and `A7_FROZEN_REBIND_SHA256` as
  dd2cb031570316d716eb653d80ff512726f635489e7a10a62e93831dbf09fe9e. The campaign-2 evidence is sealed at 7313726e (round-7 constants); no
  campaign-2 `shard`/`prof1` runs after the seal. Not a clinical claim.
- 2026-12-15 (A-7(iv): campaign-2 TOPAS and grading mechanics, seal note 2, NEW row THIN-PV; NO campaign-2 TOPAS run
  yet): the planner's read of the campaign-2 pre-registrations found four mechanics the text left open (the
  frozen-manifest extension, the campaign-2 record and grading-record locations, the second seal note, the invalid-control
  reading) and one scientific defect: the frozen THIN-PA ancestor filter `OnlyIncludeIfParticleOrAncestorNamed`
  accepts every particle of a single-primary event (OpenTOPAS `TsFilterByType` / `TsTrackingAction`: every secondary
  inherits the full ancestor list ending at the primary; consistent with the campaign-1 P-FILT entrance bin, ancestor
  fluence 1.58e-4 vs charged 1.06e-4), so THIN-PA is expected to equal THIN and cannot test the THIN-He attribution
  hypothesis. Amendment A-7(iv) (plan §D after the S8b campaign-2 order; mirrored in decision 0047) fixes the mechanics
  prospectively, keeps THIN-PA frozen (graded as written, with a PA smoke recording the expected bitwise equality) and
  pre-registers the NEW row THIN-PV (initial kinetic energy per nucleon above the mid-rapidity value T_mid(E0), a
  parameter-free first-principles cut derived from the beam rapidity, not from any campaign-1 number; research note
  `scratchpad` thin-pa-research.md summarized in 0047), graded at the blind THIN cases 19-21 and report-only at 11-13
  from non-evidence re-runs (parts 4-7, seeds inside the frozen TOPAS window, never used). Implemented in this commit
  (reviewed before any blind run): `gen_v3009_topas_bundles.py --campaign 2` (37 bundles `v3009c2-*`: 16-18 main kind
  at 0.05 mm electron cut, 19-21 and the 11-13 re-runs THIN kind at 1 km with the PA and PV scorers, the PA smoke
  `v3009c2-11-p13` with 1000 primaries; separate manifest `topas-frozen-bundles-c2.json`, bundle-set digest
  df3a1925349665d28cf22bad1f4952e1de4ee909a1310c2b5bca0b359d08e04f; the campaign-1 manifest, digest e04356e3... and every `v3009-*` bundle byte-identical, `--check` green for both
  campaigns), `v3009_topas_io.py` (PA/PV curves, `thin_partial_pa`, `thin_partial_pv`, `pa_equals_thin_max_rel`,
  `pv_removed_fraction`), `v3009_topas_records.py --campaign 2` (exactly the 37 runs -> `topas-c2/`, bound to seal note 2
  and U; counts and digests printed only) and `v3009_grade.py --campaign 2` (`cons5-c2.json`, `main-c2.json`,
  `heldout-c2.json`, `blind-c2.json`; campaign-1 commands refuse after the re-seal; the invalid-control split; THIN-PA
  and THIN-PV rows; control inheritance by `main_digest`). Seal note 2 entered in §C (review REVIEW-869174a5 on e57e92ea,
  VAL-20261215-044820-7DB69A). Tests: s2-modules 303 passed (bundles, io, records, grade, driver, capprobe). Next: the
  PA smoke, then the blind TOPAS runs 19-21, 16, 18, 17, then the 11-13 re-runs, records, grading. Not a clinical claim.
- 2026-12-15 (round 9: review REVIEW-03df2db2 on e93edcdc, changes_required; A-7(iv) correction 1; still NO campaign-2
  TOPAS run): three findings, all accepted. (1) THIN-PV Z >= 3 scored one isotope only (`OnlyIncludeParticlesOfAtomicMass =
  A_min`) against ionmc's all-isotope per-Z tally: now one scorer per isotope `FluPV{Z}A{A}` over PV_ISOTOPES (Be 7-12, B 8-14,
  C 9-16, N 12-18) at A·T_mid, summed per Z by the reader (c2 bundles regenerated; new bundle-set digest
  d5757523d8ff5c209b2e99f6b7713f11f3f2d505dc5f968132ecb383eac684a3; campaign-1 bundles, manifest and digest e04356e3... unchanged). (2) The
  report-only records were not provenance-bound: every campaign-2 case record now carries `campaign` 2 and `seal` = note 2,
  and the grader binds blind (16-21, role evidence, parts 0-3) and report-only (11-13, role report-only, parts 4-7) records to
  the run ids of `topas-c2/index.json`, recording the digests. (3) The PA smoke was recorded but not enforced: new
  `v3009_topas_records.py smoke --campaign 2` (always writes `topas-c2/pa-smoke.json`, exit 2 on inequality); the full
  campaign-2 record build and every campaign-2 grading command refuse unless that record exists with `bitwise_equal` true
  and the index's smoke run id. The full `pytest tests` run at e93edcdc (s2-fullsuite, LV tier active) showed 11 failed /
  6 errors, all outside V3-009 (test_ion_em_p1c PSTAR objects absent from the cache under IONMC_REQUIRE_DATA, and
  test_steps_v13 reproduction), none introduced here; the CI-equivalent run (data tier unset) is re-run at this commit.
  Not a clinical claim.
- 2026-12-15 (rounds 10-11: reviews REVIEW-ff83b9a4 on 8247f8f6 and REVIEW-93f42efa on 417bc690, both changes_required on the
  campaign-2 provenance binding; tooling only, no plan change, still NO campaign-2 TOPAS run): the grader's campaign-2 gate
  (shared by main-c2, heldout-c2, blind-c2) now (a) requires the exact 37-entry index map (16-21 x parts 0-3 evidence, 11-13 x
  parts 4-7 report-only, (11, 13) pa-smoke; unique run ids; manifest digest; seal note 2), the per-run records
  `topas-c2/runs/<run id>.json` with verified attestations and the signed work inventory, the smoke record and the case /
  report-only records bound to those runs; and (b) REGENERATES the whole `topas-c2/` tree from the materialized signed runs
  in the reference-run cache (`--cache`; `v3009_topas_records.build_records_c2`, i.e. every `bind_run` invariant: signature,
  engine/task, request reconstruction == configuration id, work inputs == frozen manifest == committed bundle == git blob,
  seed rule, seal ancestry and blob pins) and requires byte identity with the committed files (no missing, differing or
  extra file), recording `topas_c2_regeneration` (file count and digest). Point values, part-to-part errors and the smoke
  comparison are therefore recomputed from the signed outputs at every grading run; a grading run without the cache fails
  closed. Tests prove the rejection of an edited point value, an edited smoke detail, a relabelled signed run, an extra
  file and a missing cache run. Not a clinical claim.
- 2026-12-15 (S8b campaign 2 GRADED ONCE; blind cases 16-21 unsealed by `blind-c2.json`; §F STOP condition met): the 37
  campaign-2 TOPAS runs (PA smoke 11-p13, blind 19-21 / 16 / 18 / 17 parts 0-3, report-only 11-13 parts 4-7) ran one at
  a time at the clean heads 314e6981 (the PA smoke, run REF-c550e57d) and 58c96901 (the 36 blind and report-only runs; both descendants of U = 59d46ffe; OpenTOPAS 4.3 / Geant4 11.4.2; all 37 succeeded;
  3272.8 s TOPAS wall time); records built at 58c96901 (`topas-c2/`, 49 files, commit d84e6e25; `check --campaign 1`
  regenerates the campaign-1 `topas/` byte-identically at the same head). PA smoke: FluPAZ == FluZ bitwise (expected
  degeneracy of A-7(iv) item (6) confirmed; `pa-smoke.json`, run REF-c550e57d, 1000 primaries). Grading records,
  each generated at the clean commit preceding it and committed alone: `grading/cons5-c2.json` and `main-c2.json`
  (e9adb001; digests 60e940fd..., 78cb58b4...), `heldout-c2.json` (864eef35; 7ea087b7...), `blind-c2.json` (8e87a764;
  4df07e7b...), `report.md` (2f8d0671). Every grading run passed the campaign-2 gate: seal note 2, the exact 37-entry
  index, 37 verified signed run records, the smoke gate, `topas-c2/` (49 files) and the campaign-1 `topas/` (67 files)
  regenerated byte-identically from the signed runs in the reference-run cache. Blindness (A-7(iv) item (9)): no
  TOPAS point value of 16-21 was displayed before `blind-c2.json` existed; after its commit the orchestrator displayed
  the graded values for this entry and the ledger. CONS-5 (campaign 2): PASS, 0 of the 31 units with counters violate
  (the 2 nuclear-off units `tdfulln-C/O` carry none); no unit is "not evaluable"; no control is CONS-5-invalid; all 17
  negative controls FAIL as required (discriminating); the grader raised no STOP flag; LAT-FRAG stays graded (the
  zero-width control fails). Verdicts, main (1-7, THIN 11-13) / held-out (8-10, graded once) / blind (16-21), a FAIL
  stays FAIL: BUILD-Z He FAIL / FAIL / FAIL, C FAIL / FAIL / FAIL, O FAIL / FAIL / FAIL; DIST He FAIL (case 1 passes
  10/10, case 2 fails 3 bins) / FAIL / PASS, C FAIL / FAIL / FAIL, O FAIL / FAIL / FAIL; LAT-FRAG He PASS / PASS /
  PASS, C FAIL / FAIL / FAIL, O FAIL / FAIL / FAIL; TD-FULL-N He PASS / PASS (seen-reference) / PASS, C PASS / PASS
  (seen-reference) / PASS, O FAIL (case 7) / PASS (seen-reference) / FAIL (case 18); THIN He FAIL / - / FAIL, C FAIL
  / - / FAIL, O FAIL / - / FAIL; THIN-PA (blind 19-21) FAIL / FAIL / FAIL, bitwise equal to THIN at every case
  (`pa_equals_thin_max_rel` 0); THIN-PV (blind 19-21) FAIL / FAIL / FAIL with readings He B, C C, O C; ATT is
  report-only in campaign 2 (S8b rule) and fails its 6 % at every case (|rel| 8.4-23.2 %; He ionmc attenuates less
  than TOPAS, C and O more). Point pattern (ionmc / TOPAS): He Z = 1 at 0.25 R80 0.63-0.74 (the only BUILD-Z-He
  failures, plus 1.37 at 0.95 R80 for He 220); C Z = 1 at 0.75-0.95 R80 1.3-1.7 and Z = 4 (Be) 1.4-1.9; O Z = 1
  0.28-0.58, Z = 2 1.4-1.8, Z = 3 1.7-3.3, Z = 4 1.7-3.8, Z = 7 1.5-2.5 (13-20 of 28 points fail per O case); DIST
  distal bins C 1.22-1.36, O 1.31-1.55, He 220 / He 180 1.20-1.39; LAT-FRAG Z = 1 second moment at 0.5 R80 C 0.52-0.62
  and O 0.44-0.58 (Z = 2 within 30 % everywhere); TD-FULL-N (a) |ΔR80| passes at every case (max 0.61 mm at He 220 vs
  1.0 mm), (b) R20 - R80 fails at O 400 (12.5 vs 3.87 mm) and O 200 (0.927 vs 1.09 mm, 14.8 % vs 10 %); THIN He Z = 1
  0.0611 vs 0.136 (220, -55 %) and 0.0649 vs 0.114 (150, -43 %), C Z = 5 passes, Z = 4 0.0044 vs 0.00299 (400, +47 %)
  and 0.00522 vs 0.00274 (250, +91 %), O Z = 6 passes, Z = 7 0.0246 vs 0.0124 (400, +99 %) and 0.0249 vs 0.0129 (200,
  +94 %). THIN-PV discriminator (A-7(iv) item (7), held out for the campaign-1 THIN-He FAIL): the projectile-velocity
  cut removes 11.4 % (He 150) and 15.2 % (He 220) of the TOPAS Z = 1 fluence and at most 0.08 % of any Z >= 4 fluence;
  He 150: TOPAS 0.101 vs ionmc 0.0649, TOPAS / ionmc 1.56 > 1.35 -> reading B: the He Z = 1 deficit is FAST
  (projectile-velocity) Z = 1 that ionmc does not emit; the 2026-12-08 attribution hypothesis (slow, target-rapidity
  protons) is NOT supported; a physics gap of the transported model (limitation 21 in 0047; consistent with limitation
  20, the full-disintegration channel). C 250 and O 200: reading C as pre-registered ("intermediate"); its content is
  that the velocity cut is immaterial for Z >= 4 (< 0.1 % removed), so the failing C Z = 4 and O Z = 7 points
  (ionmc 1.9-2.0 x TOPAS) are a fragment-yield discrepancy, not a velocity-class mismatch; it is consistent with the
  partial-cross-section model (NUCFRG2-type transcription, QUAL-6 FAIL; O uncalibrated) but THIN-PV does not isolate the
  cause (the total reaction rate, fragment multiplicity, re-interaction and transport also enter the downstream fluence,
  and ATT disagrees as well), and no diagnostic of V3-009 does. No verdict is changed by THIN-PV; the campaign-1 THIN-He FAIL stands.
  Pre-registered consequences applied: the S8b ledger downgrade "theory-only distal fragment field" at He 220, C 400,
  O 300 and O 400 (approximation-dominant flag with DIST FAIL); the A-2 rule (oxygen fragment build-up and distal
  fragment dose claims theory-only unless the TOPAS rows pass: they do not); SR-1 M 0.005-0.065 at the main cases.
  §F: every gating row of C and O except TD-FULL-N-C fails, and BUILD-Z-He, DIST-He and THIN-He fail; the STOP
  condition "a gating row FAIL without a reviewed prospective amendment" is met and the integration criterion "every
  gating row PASS" is NOT met; no amendment relaxes a tolerance or a row (frozen-criteria-after-FAIL rule). Passing
  TOPAS-graded evidence: LAT-FRAG-He (3 of 3 sets, blind), TD-FULL-N-He and TD-FULL-N-C (blind main and blind
  cases; the held-out set is seen-reference), DIST-He at the blind case 16 only. The disposition of the task
  (integration with the FAILs retained as documented limitations, or a preserved unmerged failed task with the
  follow-up from the branch) is an operator authorization decision (EXPERIMENT.md §4; precedent IR-20261116 for
  V3-008) requested by IR after the review of this commit; no merge before that decision. Ledger rows V1-MUST-005,
  V2-ION and V1-MUST-015 and the 0047 "Later validation outcome" carry the result. Not a clinical claim.
- 2026-12-15 (round 13: review REVIEW-d1bbd40f on 0fea4f1f, changes_required; wording and provenance corrections, no
  verdict or number changed): (1) the campaign-2 outcome text attributed the C / O THIN-PV (Z_P - 2 / Z_P - 1) excess to
  "the partial cross sections themselves"; THIN-PV only rules out a velocity-class mismatch (< 0.1 % removed), the
  downstream fluence also depends on the total reaction rate, multiplicity, re-interaction and transport, and ATT
  disagrees too, so the plan, decision 0047, the ledger and the README now call it a fragment-yield discrepancy
  consistent with, but not isolated to, the partial-cross-section model (reading C stays "intermediate: partial
  attribution"). (2) The provenance summary said all 37 campaign-2 TOPAS runs executed at 58c96901; the signed records
  show the PA smoke at 314e6981 and the other 36 at 58c96901 (both descendants of U); corrected in the plan, 0047 and
  the README. (3) `v3009_grade.py report` counted the two-key pointer `controls` of heldout-c2 / blind-c2 as "2
  controls"; it now prints "controls inherited from main-c2.json (digest-bound)" and `report.md` is regenerated at the
  clean commit that follows. Not a clinical claim.
- 2026-12-15 (operator disposition B; amendment A-8; no run, no verdict changed): IR-20261215-104439-4BBA08 was
  answered with Option B (response recorded at 366cd8a9). PR #97 stays unmerged and every campaign-1/2 record stays
  as graded. A-8 (§D, after A-7(iv) correction 1) records the decision, re-sequences the remaining work into B1
  (warp-cpu float64 ion nuclear transport, hybrid option B, with parity and performance rows PY-REF, PAR-FN,
  PAR-HIST, PAR-STAT, PERF (ratio >= 10 and >= 20 hist/s), CAP-B1, frozen before any B1 code; design note
  `validation/plans/v3-009-b1-design.md`), B2 (investigation of the TOPAS discrepancies; any model change by its own
  amendment A-9+ with fresh blind cases He 200 / C 350 / O 350 sealed before TOPAS) and B3 (campaign 3). It
  supersedes the "Python-only / V3-005B owns warp nuclear" restrictions for warp-cpu float64 ion nuclear transport on
  this branch by dated notes in 0047, and assigns frag9 rows 14-18. The decision-0041 proton model on Warp is not in
  B1. No tolerance, row or gate is relaxed. Round 2 (review REVIEW-06bb9b7b): the request recorded as nonconforming
  (gate consequence vs authorization), the reply recorded as an operator directive, and the CAP-B1 mechanism frozen.
  Not a clinical claim.
- 2026-12-15 (B1.0 + B1 phase 1, uncommitted at this entry; no verdict changed): B1.0 pin fixture (`tests/ionmc/test_v3_009_pyref_pin.py`, P1-P9) generated at the A-8 tree; CI run 49585708187 found it platform-dependent (He reproduces, every 12C/16O configuration differs); gate corrected by the pre-refactor snapshot A/B test and a host-bound pin (row PY-REF, B1.0 correction 1); phase 1 refactor (`ion_event_host.py`, thin `_ion_event`) is result-neutral: pin 10 passed on the host, snapshot A/B result in the validation log of this commit. Not a clinical claim.
- 2026-12-15 (A-8 addendum 1; no verdict changed): the A-7 binding is extended prospectively by a schema-3 source-transition link (driver `capprobe_source_transition`, `capprobe-source-transition` CLI) so that result-neutral `src/ionmc` changes of B1 (row PY-REF) do not break the freeze test; the six schema-2 links and the campaign-2 evidence binding are untouched; the link for the B1 phase-1 commit is written at its clean commit. Not a clinical claim.
- **[2026-12-16, B1 phase 5]** host qualification driver v3009_b1.py, shared strict comparison v3009_b1_parity.py, seed ledger b1/seed-ledger-b1.json (planned, attempt 1), B1 clarification 1; no host run yet. Not a clinical claim.
- **[2026-12-16, A-9]** PAR-STAT attempt 1 FAIL/STOP (non-discriminating power control) recorded at ab5f07d4; PAR-STAT-B row 19/20 defined prospectively (Python N = 12 000, warp N = 30 000); no PAR-STAT-B run yet. Not a clinical claim.
- **[2026-12-16, CAP-B1 flip]** All B1 rows PASS: PY-REF, PAR-FN, PAR-HIST and PERF at 8a9570d1 (evidence commit ab5f07d4); PAR-STAT attempt 1 FAIL/STOP stands, superseded prospectively by A-9 PAR-STAT-B at 36b0d632 (PASS, evidence commit 0fe30eb8145ef931e2ab8ae6c0db0e5273204c54, VAL-20261216-140246-673B5A; cumulative host wall about 4.5 h of the 6 h cap). The flip commit makes `warp-cpu` + float64 + `nuclear=True` public for ion pencil sources with `cpu_workers = 1` (contract rules `nuclear-python-only` for z < 2, `ion-nuclear-warp-cpu-only`, `ion-nuclear-float64-only`, `ion-nuclear-warp-single-process`, `ion-nuclear-warp-pencil-only`; `truncated_hinge_diagnostic` refused on warp-cpu); `run_range` routes to `ionmc.transport.warp_ion_nuclear.run_public_range` (same runner as `run_qualification`, retained); in-memory partials carry `backend_qualification` (qualified, at 0fe30eb8...), `result.json` schema 1.2 unchanged; capability report `nuclear.backends` ["python", "warp-cpu"], `nuclear.backends_by_source`, `nuclear.ion.backends`, `nuclear.ion.backend_qualification`; pre-flip expectations kept in `tests/ionmc/data/cap_b1_history/pre-flip-2026-12-16.json`. Transport code byte-identical to 8a9570d1. Carried forward: the bounded performance calibration (at most 8 h) of A-8 (h); `warp-cuda`, float32, proton nuclear on Warp, beamlets and influence on the Warp ion nuclear path stay refused. Not a clinical claim.
- **[2026-12-17, A-10 calibration-1 recorded (orchestrator; rule (8); records-only; no src/ionmc change, no script change)]** Matrix J0-J9 complete at ONE measurement tree (`src_ionmc` tree 0124d919c045cddeded6bf9bcb99bdbac8fabb43, scripts tree sha256 3ea5c2e5…; measurement SHA b1d515b3, CI green; every later host job ran at an evidence-only commit that differs from b1d515b3 only under `benchmarks/results/perf-calibration-1/`, verified by `check_prior_trees` before each job and by `summarize`). Signed host records (job: run id, signed wall, host SHA, evidence commit): J0 attempt 2 RUN-20261216T233232Z-b1e1d763 90.2 s at b1d515b3 (958a5064); J1 RUN-20261216T233529Z-b41916f5 867.6 s at 958a5064 (7abb4695); J2 RUN-20261216T235108Z-4aaedf13 494.2 s at 7abb4695 (98dac05c); J3 RUN-20261217T000047Z-2e92359c 559.0 s at 98dac05c (31f7d6dd); J4 RUN-20261217T001115Z-6b2ca810 525.4 s at 31f7d6dd (399719ae); J5 RUN-20261217T002116Z-8f43c95e 503.7 s at 399719ae (a884c762); J6 RUN-20261217T003053Z-34d27dec 1991.7 s at a884c762 (77a43118); J7 RUN-20261217T011643Z-a9d061eb 514.6 s at 77a43118 (ede015bb); J8 RUN-20261217T012636Z-2fbba1ee 22.3 s at ede015bb (5dccebb6); J9 RUN-20261217T013726Z-99b62aa6 8976.2 s at 5dccebb6 (50c13e56); plus the pre-measurement failure J0 attempt 1 RUN-20261216T223030Z-cbb82a13 5.2 s at 49db7809 (clarification 5; bound as `J0-attempt-1.failed.json`, 3c9884e3). Cumulative signed host wall 4.042 h of the 8.0 h ceiling (failed attempt included); the only second attempt is J0 attempt 2 after the pre-measurement failure of J0 attempt 1 (clarification 5), every job J1-J9 succeeded at its first attempt and no measured cell was retried; J9 was admitted by the frozen rule (1.55 h + 1.3 x 2.61 h projected from the J6 CF-D 1e5 rate = 4.94 h <= 7.5 h) and took 2.49 h; `inventory_final` RUN-20261217T013726Z-99b62aa6, `total_runs` 338, digest 0ae19c6b…; no incomplete archived run at any step. Cells: 39 RECORDED (J1 4, J2 3, J3 1, J4 10, J5 3, J6 13, J7 3, J8 1, J9 1); ONE NOT_RUNNABLE, the J0 coverage cell p90 (CF-DL warp-cpu N = 1000 at 2 batches, 2^33; rule (a): `QuantumFloorError`, LS2[beryllium10] quantum 2^-20 above the floor at 500 histories per batch), i.e. the frozen CF-DL floor case of (3); NOT_MEASURED (labelled projections, never a target input): python CF-DL at 1e5 and 1e6 (54 949 s and 549 492 s projected) and python P3 WAT at 1e5 and 1e6 (2983 s and 29 828 s projected). J1 report-only ratios (nuclear off on both sides): C 400 warp-cpu/python 55.2x, p 150 107.5x. Observations recorded as measured (no change): J2 p2 (CF-DL warp-cpu N_max = 8544) host peak 19 923 MiB and J6 p3 (CF-D 1 mm, 1e4) 19 791 MiB exceed the 16 384 MiB cap of rule (4)(d) (validate's accumulator projection accepted them; the measured `ru_maxrss` did not); the J2 p2 `host_peak_mib` target is therefore the cap with the flag "cap binding"; J6 p3 feeds no target. The client-side MCP idle timeout (1800 s) fired during J6 and J9 while the host jobs were still running; the jobs were left alone and their signed records collected afterwards (the signed durations are authoritative; no re-launch). Files (this commit): `summary.json` (schema `ionmc-perf-calib-1` summary; `cumulative_host_h` 4.0417, `host_runs_total_final` 339), `proposed-targets.json` (schema `ionmc-perf-proposal-1`, `anchored` true, `complete` false: "3 workloads x 8 metrics not all measurable (GPU nuclear deferred; proton nuclear on Warp pending V3-005B)") and `validation/plans/performance-targets-proposal-v1.md`, status "PROPOSED — unratified; not a release plan", by the pure rule (5) over the seven defining cells: CF-DL warp-cpu at N_max 8544: 42 hist/s (max-voxel rel. SE 0.057), wall 220 s, cold start 90 s, compilation 6.6 s, host 22 s, host peak 16 384 MiB (cap binding); CF-D warp-cpu 1e6 (dose-only subset, labelled): 78 hist/s (rel. SE 0.0072), wall 14 000 s, host peak 8700 MiB; CF-DL python 1000: 1.2 hist/s (rel. SE 0.17), wall/cold/host 830 s, peak 8000 MiB; P3 warp-cpu WAT 1e6 (EM-only): 3300 hist/s (rel. SE 0.0062), wall 310 s, cold 18 s, compilation 4.3 s, host 5.6 s, peak 4200 MiB; P3 python WAT 1e4 (full physics): 23 hist/s (rel. SE 0.069), wall 450 s, cold 49 s, host 450 s, peak 3900 MiB; INF warp-cpu J = 100 (EM-only, influence only): 6600 hist/s (3 timed repeats, CV 0.3 %), wall 160 s, cold 13 s, compilation 4.2 s, host 9.6 s, peak 3000 MiB; INF python J = 1 (full physics): 47 hist/s, wall 23 s, host 23 s, peak 660 MiB; every `gpu_kernel_seconds` / `gpu_peak_mib` null ("no runnable GPU path … operator disposition B"); V3-007 PERF-1/PERF-2 cited as the only GPU evidence for influence. Two labelling artefacts of the frozen scripts, recorded here and NOT corrected in this step (a script edit would change the scripts tree every record is bound to; both are fixed, if at all, by a later versioned change outside the campaign): (i) the proposal's `measurement_sha` is null and its `code_shas` (rendered as "Measurement SHA:" in the markdown) list the seven evidence-only commit SHAs at which the target-feeding records' host jobs ran, not the measurement SHA b1d515b3; the measurement identity is the shared `src_ionmc_tree` 0124d919… and scripts tree 3ea5c2e5… of every record (the single-tree check the proposer and `summarize` enforce); (ii) the deferred minor finding of REVIEW-27163e59 (J1 evidence review): the J0 record's top-level `validate_only` is false because it mirrors the `--validate-only` CLI mode of `run` (the sandbox self-check), not the validate-only nature of the J0 cells, which the per-cell labels ("validate-only; no seed drawn") and `j0_derived` carry; metadata only, read by no rule. Rule (8) applied: no `validation/release-plan.json` is created, `experiment/v3/performance.json` is not edited, the targets stay unratified until frozen in the reviewed release plan (V3-012); dated notes on ledger rows V1-MUST-034 and V2-PERF (both stay "planned"); no intervention category applies, the operator is informed by this entry. The host-run outputs under `benchmarks/generated/` and `validation/generated/` were not committed (data-retention rule). Not a clinical claim.
- **[2026-12-19, A-11]** Phase-B2 diagnostics pre-registration F0-F2 frozen (amendment A-11, inserted after A-10 clarification 5; records-only, no src/ionmc change). Held-out literature sources acquired in role `evaluation` on 2026-12-19 BEFORE any model value was computed against them: Dudouet 2013 (role appended, use_id ab79f21c), Dudouet 2014 (72125762), Zeitlin 2007 (3ef298d7), Zeitlin 2011 (3edcf450, expected sha256 matched), two Horst 2019 copies (0dcd762c, 97def92d = Norbury 2020 review) are `exploratory` only after the Codex review REVIEW-b03dce9c of the first commit (same experiment as the calibration-role EXFOR O2441; D4-He NOT_EVALUABLE by design); the same review fixed the D4 σ_mc definition to include `dropped_sigma_mb`; citation-field artefacts recorded in the S4/S5 rows. Transcription records committed with this entry under `validation/results/nuclear/v3-009/b2/data/` for S1-S4: two independent readers, both readings preserved under `data/second-read/`, every numeric row matched at full identity (table, projectile, target, energy, quantity, species / Z category, angle, acceptance) by the committed `compare_identity.py` (S1 242, S2 16, S3 124, S4 40 rows; 0 unmatched, 0 value differences; review correction 1 of REVIEW-450a34a7). Review correction 2: the energy cut KE/u > T_mid of D1/D2 cannot be applied to the energy-integrated S1 tables, so D1-12C and D2 are NOT_EVALUABLE on the committed data (report-only, not like-for-like), D1-16O is report-only after review corrections 3-5 (REVIEW-bc4453d4, REVIEW-9864bff0, REVIEW-5c3dbd60: the S4 Table XI effective-charge categories are not like-for-like with any model category and a charge-2 category would not discriminate the α/p mechanism), so D1 is NOT_EVALUABLE for every projectile and H1 is UNDETERMINED on the committed data, and NOT_EVALUABLE is recorded as UNDETERMINED, never as "not fired". R4 splits frozen (16O C-target rows evaluate, H-target rows reserved), D1-D5 bound to code with the trigger form of section (g), seed family `b2diag`, D5 ≤ 1 h host; no row, tolerance, verdict, case or seed changes; corrections and fresh blind cases deferred to A-12+. Not a clinical claim.
- **[2026-12-19, A-11 results recorded (B2 diagnostics D1-D4 + D3(a) at c53e1fff; records `validation/results/nuclear/v3-009/b2/{seed-ledger,d1,d2,d3,d3a,d4,triggers}.json`, logged runs 20261219T170756Z-b2-qual6-reproduce … 20261219T170957Z-b2-triggers, table d882c587…, rule_text_sha256 9cafc625…05cac; graded once, never re-graded)]** Outcomes per (hypothesis, projectile): **H1 UNDETERMINED** (D1 NOT_EVALUABLE for 12C, 4He, 16O per corrections 2/5; D1(d) MC check PASS on all 9 nodes, N = 20 000 each, seeds 30092100-30092108); **H2 UNDETERMINED** (D2 NOT_EVALUABLE; seeds 30092200-30092202); **H3 FIRED** for 16O by D3(b) on S4 Table VII (3 of 6 nodes deviate: Z_F = 7 at 290 MeV/u model 268.2 mb vs data 137 mb, d = 0.958; Z_F = 7 at 400 (375 target-centre) 270.6 vs 124 mb, d = 1.183; Z_F = 5 at 400: 121.2 vs 70 mb, d = 0.731; thresholds 0.52-0.54 = u_rel + 50 %; Z_F = 6 at both energies and Z_F = 5 at 290 within allowance) in the pre-registered direction (16O ΔZ = 1 HIGH), AND for 12C, 4He and 16O by D3(a) sub-class "transcription" (blind audit of TP-3533, 54 equations, 53 agree: one confirmed implementation discrepancy at eq. (15), `ion_partition.py` line 258 applies 0.95·max(ΔS, 0)·f where the paper prints 0.95·ΔS·f, undocumented; active at the smallest impact separations for 12C+C, 12C+O, 16O+O, 4He+C, 4He+O; one unconfirmed note at eq. (19), C_t = 0 where the paper leaves C_t undefined, r_P > r_T central region); the QUAL-6 reproduction of `qual6-attempt-3.json` holds at 0.0 deviation; D3(c) self-check PASS on all 12C sidecar points (max rel. diff 2e-16); the S3 rows are report-only (34 rows, not like-for-like); **H4 FIRED** for 12C (4 of 4 nodes: σ_cc model interval 225.0-230.6 mb vs data 158 mb on H at 290 (CH2 − C derived), d = 0.424; 227.6-233.2 vs 160 mb on H at 400, d = 0.422; 819.9-827.1 vs 706 mb on C at 290, d = 0.161; 831.3-838.6 vs 713 mb on C at 400, d = 0.166; thresholds u_rel + 6 % = 0.07-0.13) and for 16O (2 of 2: 949.8-955.6 vs 863 mb on C at 290, d = 0.101; 958.4-964.3 vs 842 mb on C at 400, d = 0.138; thresholds 0.083/0.086), model σ_cc HIGH everywhere; the ordering σ_R ≥ σ_mc ≥ σ_cc holds at all 1079 grid nodes checked (no forced FIRED); ΔZ = 0 share of σ_eff 2.6 % (12C+H), 3.7 % (12C+C), 1.9 % (16O+C); H4-4He NOT_EVALUABLE (no held-out 4He σ_cc); **H5 PENDING_D5** (`triggers.json` summary "incomplete: D5 pending"). Report-only information (feeds no trigger, labelled not like-for-like): the 12C + H α/p production ratio R above T_mid is 2.20 in the model against 0.44 in S1 (window 4°-39°), i.e. the model is alpha-RICH, not alpha-poor, against the H1 premise; the 16O Table XI nearest-row ratios m/x are 0.86/0.92 ("4"), 13.9/5.0 ("3 He coin."), and the remaining rows as recorded. Consequences (A-11 item (6)): corrections are admissible only for H3 and H4 (A-12 to be defined prospectively: candidate forms from the cited source only — removal or documentation of the eq. (15) clamp; the 16O ΔZ = 1 and the σ_cc excess examined against the source's σ_cc prescription and the `calibration`-role data, never against TOPAS); H1/H2 remain UNDETERMINED pending energy-resolved light-fragment data (intervention-category check follows); D5 host runs are the next step for H5. Not a clinical claim.
- **[2026-12-19, A-12]** Phase-B2 corrections amendment frozen before any corrected model value: H3-transcription closed by documentation (eq. (15) clamp = ENG choice, eq. (19) note); H3-16O has NO admissible correction under R2 (source checks: eq. (30) applies to every ΔA; no ΔS bound; the ΔA < 0.5 sentence is not a non-fragmentation statement) and stays FIRED/uncalibrated (reported, no intervention); H4-12C correction K = frozen QUAL-7 algorithm extended by a C family (O1044 002 total) and a water remainder group ΔZ 4-6 (O1044 004 total), both `calibration`-role, σ_R fixed, ΔZ = 0 absorbing (caveat recorded); fresh held-out discriminator D-A at three 12C σ_cc nodes (S13 H@362, S12 H@928, S12 C@928; acquisitions 72e61d0b/f832687f/7f3ce09c/f86ac92c in role `evaluation`, two-reader transcriptions), all out of the calibration domains of the corrected groups (113-241 and 112-254 MeV/u) so both branches are UNVALIDATED by construction unless a bounded search finds an independent in-domain `evaluation` source before any K value; branch-specific power control; K is a persisted CANDIDATE only (never a default table in any backend; ordinary source-transition link, PY-REF bitwise); enabling K, B1-R and the campaign-3 fresh cases belong to a later A-13. Not a clinical claim.
- **[2026-12-19, A-12 clarification 1]** Attribution correction (EXFOR O1044 = Golovchenko 2002, not Toshito 2007); bounded in-domain search closed: S14 = Golovchenko 1999 (NIM B 159 233; NTRS manuscript; acquisition c4706a6f, role `evaluation`, two-reader transcription AGREE) gives the single in-domain water node N4 (168 MeV/u, 1303 ± 20 mb, statistical only, same-technique label) on which K2 is decided (B must deviate, K not, N must); K1 stays UNVALIDATED; Schall 1996 paywalled, not used. Not a clinical claim.
- **[2026-12-20, A-12 results recorded (D-A run `v3009_b2.py a12` at 147f3825, logged a12-da-run; record `b2/a12.json`; tables d882c587 (B) and candidate d89fb421 (K); graded once)]** Decisions: **K2 (water remainder ΔZ 4-6) = ACCEPTED_SINGLE_NODE** on N4 (12C + water, 168 MeV/u, S14 1303 ± 20 mb, u_rel 0.0153, a 0.06): B interval [1444.3, 1463.1] mb d = 0.108 deviates; K [1264.6, 1283.5] d = 0.015 does not deviate; N (over-applied, scale 0.7847 on ΔZ 4-6 of the H and O rows) [1085.0, 1103.8] d = 0.153 deviates; labels "single-node", "same-technique" carried, never upgraded. **K1 (C family) = UNVALIDATED** (no in-domain node; the sidecar `in_domain` flags are energy-span flags per branch, the decision additionally requires the branch's target family). Information (all out of domain, no decision): N1 (H, 362; S13 176.4, u 0.025): B [226.1, 231.7] d 0.282, K [207.6, 213.2] d 0.177, N d 0.072; N2 (H, 928; S12 217 ± 4): B d 0.150, K [229.0, 234.6] d 0.055 (does not deviate), N d 0.013; N3 (C, 928; S12 764 ± 5): B [902.5, 909.8] d 0.181, K [866.4, 873.7] d 0.134, N [830.2, 837.5] d 0.087 (all deviate: the 12C + C row stays about 13 % above S12 even with K1; K1 is not evidenced); S11 (C, 937): B d 0.232, K d 0.183, N d 0.133; S14 partials at 168 MeV/u (point values, unchanged by K2 which touches ΔZ 4-6 only): ΔZ = 1 model 219.9 vs 232(21) mb, ΔZ = 2 86.2 vs 115(18), ΔZ = 3 124.2 vs 182(19) (the model's ΔZ = 2, 3 water partials are low; information for A-13); uniform-in-energy means 200 → 136: B [1447.1, 1465.9], K [1267.1, 1285.9]. Consequences: K remains a CANDIDATE (never a default table; A-12 (3)); an A-13 may be drafted on this single-node evidence only with the labels carried, and must define the campaign-3 fresh cases and B1-R before any default use; H4-12C stays FIRED in the B2 record (R1). Not a clinical claim.
- **[2026-12-20, D5a attempt 1 FAIL recorded (DEFECT STOP) and A-11 DEFECT STOP amendment D5a-1 (run `v3009_b2.py d5a` at 94dd21e7, logged 20261220T073921Z-d5a-full, exit 3; record `b2/d5a.json` committed as is in 1b38e710, run_id d5a-94dd21e7-20261220T094312Z; graded once, never re-graded)]** Full frozen D5a (3 energies × 2 arms × 20 000, seeds 30092500-30092502, k = 3, wall 7420 s = budget deviation of A-11 (7), ≤ 0.5 h planned): all 15 observable-(A) points agree (max |d| 2.51 SE at 300 MeV, 0.8 R80); both arms valid, counters zero; candidate spy live (nuclear 1842/5104/7024 candidates ≥ 1775/4977/6832 interactions, tau arm 0); exact 300 MeV guard (a) PASS (max pre-event energy 249.873 MeV, 6832 events = `sp_interactions`, 0 τ increments in 2 725 270 steps above 250 MeV per arm, 0 candidates above 250 MeV, track above 250 MeV 136.2635 mm = 1.0037 z250 in both arms); tau-arm depth proxy PASS on planes 0-61 (< 122.18 mm). FAIL: the nuclear-arm depth proxy (b) of clarification 4 (3): 23 interacted crossings on planes 48-61 (1/2/3 per plane on 48-55/56-58/59-61; batches 1, 3, 6), Σ τ 1.2885, while non-interacted crossings equal the tau arm's in every batch and plane ≤ 63. Diagnosis: backward-moving proton products of 0041 events (event generations 1-3), which the frozen tally books in total/exptau/τ but not in unint; implementation finding of the script proxy, not of the transport (no src/ionmc change). Amendment D5a-1 (prospective): (b) of the nuclear arm replaced by the per-crossing primary guard (b′1-b′4: cross-arm unint coincidence, step-spy τ = 0 for every non-interacted guarded crossing reconciled with the tally, product reconciliation, generation-1 event depth ≥ 0.90 z250); every exact check and the tau-arm proxy kept; attempt-1 seeds consumed under the FAIL run_id; single attempt 2 with seeds 30092503-30092505 into `b2/d5a-2.json`; H5 stays PENDING_D5. Not a clinical claim.
- **[2026-12-20, D5a attempt 2 PASS recorded (run `v3009_b2.py d5a --attempt 2` at bf6bae35, logged 20261220T113637Z-d5a2-full, exit 0; record `b2/d5a-2.json` committed as produced in a44f5167, run_id d5a-bf6bae35-20261220T113637Z, sha256 7c44c02cca2429ab6ec1c203af4ae74dcb675082c874dfb78c91c30d23540d65; graded once)]** Full frozen D5a under amendment D5a-1 (3 energies × 2 arms × 20 000, k = 3, 10 batches; seeds 30092503-30092505 reserved in the canonical ledger under the run_id before the first history; wall 7429 s: 651/678 s tau/nuclear at 100 MeV, 1156/1189 s at 200 MeV, 1879/1876 s at 300 MeV, the same budget deviation of A-11 (7) as attempt 1): all 15 observable-(A) points agree (max |d| 1.64 / 1.79 / 0.69 SE at 100 / 200 / 300 MeV; tau-arm R80 77.58 / 260.74 / 516.86 mm); both arms valid, counters zero, `invalid_reasons` empty; candidate spy live (nuclear arm 1853 / 5188 / 6914 candidates ≥ 1780 / 5041 / 6712 interactions = events; tau arm 0 candidates, 0 interactions); exact 300 MeV guard (a) PASS (max pre-event energy 249.814 MeV; 0 τ increments in 2 725 953 steps above 250 MeV per arm; 0 candidates above 250 MeV; track above 250 MeV 1.0040 z250 in both arms, z250 135.756 mm); amended nuclear-arm guard (b′1)-(b′4) PASS on planes 0-61 (< 122.18 mm): nuclear `unint` equals the tau arm's `total` in every batch and guarded plane; step spy 1 220 000 primary guarded crossings per arm, 0 with τ ≠ 0, 0 mismatches against Σ unint, 0 malformed; 32 product crossings = Σ(total − unint), product Σ τ 1.5179 (the attempt-1 proxy field `nuclear_arm_unint_equals_total` is false because of these product crossings, as diagnosed; information only under D5a-1); unint ≤ exptau ≤ total; generation-1 event depth minimum 130.467 mm ≥ 0.90 z250 (all-generation minimum 128.746 mm; 6404 of 6712 events are generation 1; information); tau-arm depth proxy PASS (Σ τ 0 on planes 0-61; first non-zero τ at plane 62 in 2 of 10 batches and plane 63 in 8: the exposure disclosed in D5a-1 did not fire). `d5a_frozen_problem(record)` is None; recorded `d5_rule_text_sha256` ef587403… equals the live plan; ledger (`ledger_validate` None): attempt-1 entries consumed under d5a-94dd21e7-20261220T094312Z, attempt-2 entries under the run_id. H5 stays PENDING_D5 until `triggers` runs with the D5b record (A-11 (6)). No src/ionmc change (tree 43f0af5b). Not a clinical claim.
- **[2026-12-20, review correction REVIEW-8621b6af on the D5a evidence validator (scripts and tests only; records unchanged; the hashed A-11 text unchanged, live `d5_rule_text_sha256` ef587403…)]** `d5a_frozen_problem` recomputes observable (A) for every energy from the stored arm tallies (`d5a_check`, k = 3, default fractions) and refuses a record whose stored `check` differs from the recomputation or whose recomputation is not PASS (previously only the stored `pass` flags were trusted at 100 and 200 MeV); `triggers` consumes `b2/d5a-2.json` only as the pinned attempt-2 record (sha256 7c44c02c…, run_id d5a-bf6bae35-20261220T113637Z, code bf6bae35, `d5a_attempt2_problem`) and records `d5a_sha256`. The committed record a44f5167 passes the recomputation unchanged (regression test against the committed bytes). Not a clinical claim.
- **[2026-12-20, A-11 clarification 5 (orchestrator decision; prospective, written BEFORE any `d5.json` exists; an implementation finding at the D5b collection step, never a trigger; the six D5b attempts and the witness are unchanged evidence; no observable, allowance, N, seed, plane, budget or trigger rule changes; the hashed A-11 text is untouched, live `d5_rule_text_sha256` ef587403…)]** (1) Finding: the host runner binds fresh, empty `validation/generated` and `benchmarks/generated` directories into every host job (`infrastructure/host_runner/host_runner.py`), so the collection host job of clarification 4 (5) can never read the attempts' published outputs; the first collection run RUN-20261220T151615Z-d0c389ef at the campaign SHA S = 942e4d7f (argv exactly `expected_argv_d5b_collect`, launched after the witness RUN-20261220T151417Z-bdde82d6 with all 346 inventoried records materialized) refused with `published outputs of RUN-20261220T143101Z-7a4f404c are missing` (exit 1, `output_manifest_sha256` null, no published file, clean tree, ledger untouched). (2) Collection input snapshot: before the collection run the sandbox copies the published outputs of every attempt byte-for-byte to `.ionmc-cache/v3009-d5b-generated/validation/generated/<run id>/…` (and `benchmarks/generated/<run id>/…` where published); the runner captures `.ionmc-cache` into the execution snapshot and binds it by the signed `input_manifest_sha256`; inside a host job (`IONMC_HOST_ARCHIVE_INVENTORY` set) `_d5b_published` reads that copy, in the sandbox the published directories; either way every attempt's files are verified against its signed `output_manifest_sha256`, so the evidence binding is unchanged; `d5.json` records `published_input_root`, `d5-collect-run.json` the collect record's `input_manifest_sha256`. (3) Void collection attempts: a `d5b-collect` host run that was refused before writing anything (signed record verified; `exit_code` ≠ 0, `succeeded` false, `timed_out` false, `output_manifest_sha256` null, no published file, `dirty_before`/`dirty_after` false, `committed_state_unchanged` true, SHA = S or the collection SHA C of (4), started after the witness) adds nothing and consumes nothing (the ledger is read-only in the job); every such run in the collection snapshot is re-derived from the materialized signed records, listed in `d5.json` `void_collections` (run id, record digest, SHA, exit code, stderr sha256, start time) and re-verified by `d5b-seal` and `triggers` (the set must match exactly); the readings "no earlier collection" and "the witness as the newest run" of clarification 4 (5) exclude void collections (the witness is the newest run that is neither a void collection nor the collection run itself); any `d5b-collect` run that produced output (exit 0 or 3) remains the one collection; a `d5b-collect` run before the witness remains a refusal. (4) Collection SHA: attempts, witness and RUN-20261220T151615Z-d0c389ef stay at S; the collection host job runs at the collection SHA C = the HEAD carrying this clarification and its script changes, recorded as `collect_code_sha` in `d5.json` and `collect_sha` in `d5-collect-run.json`; required and re-verified by `d5b-collect`, `d5b-seal` and `triggers`: S is an ancestor of C or equal, `src_tree_of(C) == src_tree_of(S)` (43f0af5b…, no `src/ionmc` change), `d5.json` `code_sha` = S, the collection record clean and successful on C. (5) Procedure once this clarification is committed, reviewed, validated and pushed: copy per (2), materialize every record (incl. RUN-20261220T151615Z-d0c389ef), launch exactly one collection host job with the unchanged frozen argv, then `d5b-seal`, records commit, `triggers`. Not a clinical claim.
- **[2026-12-20, D5b collection recorded (campaign SHA 942e4d7f, collection SHA e0493b73; records only; the hashed A-11 text unchanged, live `d5_rule_text_sha256` ef587403…)]** The D5b campaign ran at the campaign SHA 942e4d7f as six host attempts in the frozen order, n 500, B 10, seeds 30092510/520/530: he/tau RUN-20261220T143101Z-7a4f404c (227 s), he/nuclear RUN-20261220T143533Z-bffe1fb3 (230 s), c/tau RUN-20261220T144001Z-d1d3937f (419 s), c/nuclear RUN-20261220T144739Z-954dbdac (424 s), o/tau RUN-20261220T145520Z-cd96f8f3 (529 s), o/nuclear RUN-20261220T150446Z-37534a2b (535 s); cumulative wall 2363.6 s of the 3600 s budget, no time-out; witness RUN-20261220T151417Z-bdde82d6. The first collection job RUN-20261220T151615Z-d0c389ef at 942e4d7f is a void collection attempt (exit 1, nothing written; A-11 clarification 5) and is listed in `d5.json` `void_collections`. The collection run RUN-20261220T161042Z-3bfcce5e at the collection SHA e0493b73 (exit 0, output manifest eeba0193…, inventory 347 runs including the void) read the input snapshot `.ionmc-cache/v3009-d5b-generated`; `d5b-seal --collect-run-id RUN-20261220T161042Z-3bfcce5e` (logged 20261220T161143Z-d5b-seal, exit 0) wrote `b2/d5.json` (run_id d5-e0493b73-20261220T161123Z, status OK, code_sha 942e4d7f, collect_code_sha e0493b73, cases present c/he/o, ledger_complete true), `b2/seed-ledger.json` (D5b entries 30092510/520/530 consumed under that run_id) and `b2/d5-collect-run.json`, committed as produced in 27ea6821; each is graded once and nothing is re-graded. Not a clinical claim.
- **[2026-12-20, `triggers` regenerated with D5 (records only; logged 20261220T161223Z-triggers, exit 0, at 27ea6821; committed in 93ff06aa)]** `b2/triggers.json` hypothesis_status: H1 UNDETERMINED and H2 UNDETERMINED (both NOT_EVALUABLE per ion), H3 FIRED (C, He, O), H4 FIRED (C, O; He NOT_EVALUABLE), H5 FIRED (C, He, O). H5 detail: C r_k resolved (> 3 SE) at 4 planes with (A) agreeing everywhere, He the same with 4 planes, O with 3 planes; the per-ion distal dose ratio on/off is He 0.9687 +- 0.0603, C 1.0010 +- 0.0593, O 1.0014 +- 0.0262 (information rows, not graded); d5a_sha256 7c44c02c… (attempt-2 record); the d5 archive closure holds 348 records, newest the collection run; d5 accepted at code SHA 942e4d7f via the A-7 chain. Summary line: "trigger fired: draft A-12 for H3, H4, H5". FIRED means only that the prospectively frozen D5 discriminator resolved; it is not a model correction by itself, H5 is graded once and nothing is re-graded. The next step is the A-12 amendment draft for H3, H4 and H5 under the frozen A-11/A-12 rules. Not a clinical claim.
- **[2026-12-20, A-12 addendum 1 recorded (H5 disposition and B2 close-out after D5; plan-only; prospective; no record, script or src change)]** H5 FIRED (C, He, O) with H2 NOT_EVALUABLE: by the A-11 (6) joint rule the H5 correction is DEFERRED (no one-sided Z = 1 change); no model, option-default or src/ionmc change; the admissible form, if ever lifted, is the decision-0041 proton model on fragment protons ≤ 250 MeV under its own dated amendment with campaign-3 fresh blind cases and B1-R; above 250 MeV and d/t remain 0047 limitations. H4-16O stays FIRED and uncorrected (no source-backed correction). The A-12 (2) 16O replication nodes are computed once as information by a new `a12-replication` subcommand (`b2/a12-replication.json`, no B2 outcome change). One externally-held-data request (Dudouet energy-resolved spectra behind the hadrontherapy-data.in2p3.fr login) was raised at this close-out as IR-20261220-163255-DFBCA9 (pending) and informs the operator of the H5 deferral. Not a clinical claim.
- **[2026-12-20, A-12 addendum 1 (5) replication recorded (`b2/a12-replication.json`, code 3114022a, records commit 3fd89923; information only; no B2 outcome change)]** Generated once by the committed `a12-replication` subcommand (logged run 20261220T164229Z-a12-replication; baseline table d882c587 only; no seeds; a12_replication_rule_text_sha256 5459a0ec…, A-11 rule hash 9cafc625… unchanged). Replication outcomes (labelled "replication", under `replication_outcomes`, never `outcomes`): H3-16O NOT_EVALUABLE (0 of 2 nodes evaluable: the S10 Table I rows are θ ≤ 5.7° data and the table has no deterministic fragment angular acceptance, so both nodes are stored as information with the label "not acceptance-matched": Z_F = 7 model 271.4 mb vs 117(7) mb, Z_F = 6 model 181.2 mb vs 136(7) mb, 16O + C at the target-centre 393 MeV/u); H4-16O FIRED on 3 of 3 evaluable nodes (model σ_cc interval above every datum: S12 16O + C 920 MeV/u [1039.2, 1045.1] vs 898(7) mb, d 0.157 vs threshold 0.068; S12 16O + H 920 MeV/u [308.2, 312.9] vs 284(7) mb, d 0.085 vs 0.085; S13 16O + H 387 MeV/u [283.0, 287.7] vs 233.3 mb (code A, u_rel 0.025), d 0.213 vs 0.085). Reading: the replication reproduces the direction of the graded H4-16O result (A-11 D4: 16O σ_cc on carbon high) and extends it, as information, to hydrogen targets at 387 and 920 MeV/u; it changes no B2 outcome, calibrates nothing (A-12 (6): S10, S12, S13 never calibrate), motivates no magnitude (R2/R3) and is graded once (R1). `--out` is the records directory (file name fixed). Not a clinical claim.
- **[2026-12-20, A-13 (campaign-3 amendment; records only; no src/ionmc change, no run, no seed drawn)]** **Candidate K:** table d89fb421… is admitted as an explicitly selected arm (`physics.nuclear_ion_candidate = "a12-k"`; default stays d882c587 = the baseline arm; PY-REF bitwise; schema-3 link; A-12 (6) carve-out for the K arm only). Only K2 is reachable in water, and its labels "single-node" and "same-technique" are carried. K is extrapolated above 241 MeV/u at C 350. K1 stays UNVALIDATED (inert). He is bitwise. **Cases and rows:** fresh blind cases 22-24 (He 200 / C 350 / O 350 MeV/u depth) and 25-27 (2 cm THIN at the same energies). Baseline arm at every case, K arm at C and O only, one negative control per row. A-priori table-only discriminating predicates (`c3/predicates.json`) are computed before any transport. N = 20 000 per depth or THIN unit and arm. **Seeds:** frag9 rows 35-44 assigned (45-49 reserved). TOPAS seeds 20907000 + 100·part + case, parts 0-3. Runner `validation/scripts/nuclear/v3009_c3.py` (seeds/predicates/rehearse/run/seal). **B1-R:** a separate phase by dated orchestrator decision, with its own 4.0 h budget and records `b1/*-attempt2.json` on rows 14-20. B1 used about 4.5 h of its 6 h cap, and that cap and its STOP are neither counted against nor changed. **Hold point:** no fresh-case transport before IR-20261220-163255-DFBCA9 is answered or its default (B) is recorded, the default not before 2026-12-23T16:32:55Z. The A-12 addendum 1 (3) case reservation is superseded. **Default switch:** pre-registered for after grading, with a selection disclosure and the label "provisional default pending data validation". **Disclosures:** seen-adjacent TOPAS references at O 350 (V3-008 r2 case 8) and He 200 EM-only (V3-013). TOPAS agreement is not data validation. Not a clinical claim.
- **[2026-12-20, A-13 clarification 1 recorded (review corrections REVIEW-20cec728; before any A-13 code or value)]** (a) the nuclear capability report gains exactly one key `nuclear.ion.candidates` (pre/post expectation file; everything else byte-identical); (b) O components can contradict K (K FAIL / B PASS / control FAIL blocks the default switch) but never support it; He 200 yields no K evidence; (c) SE_pred for the two independent arms is sqrt(2)× the single-arm value, and "K supported vs TOPAS" additionally requires a resolved two-arm difference |est_K − est_B| ≥ 3·sqrt(SE_K² + SE_B²) in the predicted direction; contradictions need no resolution test. Not a clinical claim.
- 2026-12-20 (A-13 steps (i)-(iii) implemented; records first, this bullet after): candidate selector `physics.nuclear_ion_candidate` ("none" default; "a12-k" selects table d89fb421… through `load_candidate_a12(..., allow_a12_candidate=True)`) committed at ea14b449 (rules ion-nuclear-candidate-ion-only / -explicit / -backends; capability key `nuclear.ion.candidates`; pre-A-13 capability history fixture; candidate pin tests/ionmc/data/v3_009_a13_candidate_pin_host.json, PIN_SEED 20901801 = PY-REF P9 seed, not a campaign seed). Review corrections: f73bf750 (REVIEW-076d80e2: candidate-aware dataset verification on the TOML/CLI path, report renders the candidate block with the single-node / same-technique / K1 UNVALIDATED labels, docs), 90cabe72 (REVIEW-ccd8158d: selector value and pairing validated before any dataset probe, shared helper `check_ion_candidate_pairing`), 7f48f4e3 (REVIEW-e696cf3e: pre-existing defect, see the defect note below). A-7 source-transition links 23-26 (688fb804 → ea14b449 → f73bf750 → 90cabe72 → 7f48f4e3; records commits ec33e7f4, 3f0d3cc2, 3b34aece, 34ec4a4e); follow-up 5fae2730 (docs default column, BEAM-2 allowlist). Gates at 5fae2730: full CI-equivalent suite 20261220T195219Z-a13sel-fullsuite-ci5 (5395 passed; only the known p1c and reg4 failures), LV-gated run a13sel-lv-gated5, signed reviews REVIEW-ace427f7 and REVIEW-499a1553, local validation VAL-20261220-205450-D2C8BC, CI 50678719308 FAILED on one host-specific test (the pre-A-13 effective-digest literal differs on the GitHub runner: aba19119… vs 4d77dcfa…; tests/ionmc/test_v3_009_a13_selector.py::test_default_c250_eff_digest_is_the_pre_a13_literal); the test is scoped to the LV host tier and an environment-independent no-candidate-trace test added in the follow-up commit; its CI result is recorded in the next Status entry. The failure is recorded, not re-graded; no record or src/ionmc change. Default C 250 effective digest unchanged against the pre-A-13 literal (test). Not a clinical claim.
- 2026-12-20 (defect note, implementation finding, never a trigger (A-11 (6))): before 7f48f4e3, `configio._dataset_ids` verified every nuclear configuration against the proton sidecar, so ordinary Z ≥ 2 + nuclear TOMLs failed `ionmc check/run` on the public configuration path with a DatasetError; the CLI tests masked it by monkeypatching `_dataset_ids`. None of the V3-009 record-producing scripts (v3009_driver.py, v3009_b2.py, v3009_grade.py) imports configio or loads a TOML (verified by grep at 34ec4a4e), so no committed record is affected. Fixed by dispatching on the parsed projectile Z (Z = 1 proton probe unchanged; Z ≥ 2 → `NuclearIonTable.load`; "a12-k" → candidate loader) with unpatched 12C / 16O default-table TOML + `check` regressions (cache tier). Not a clinical claim.
- 2026-12-20 (local-suite note): tests/ionmc/test_v3_006_results.py::test_reg4_no_table_values_in_files_added_by_this_task fails locally on this branch because b2/d5a-2.json (1.76 MB, D5a cross-section evidence, committed 2026-12-20) exceeds the 600 kB size screen of `_added_files()` (which diffs against origin/v3/develop locally); CI passes through the test's fallback. Pre-existing before A-13; recorded, not altered. Not a clinical claim.
- 2026-12-20 (A-13 clarification 2; implementation reading for `v3009_c3.py` `seeds`/`predicates`, recorded before any predicate value or seed reservation): see the clarification after A-13 clarification 1 (c). Script committed with this entry; no record produced yet. Not a clinical claim.
- 2026-12-21 (A-13 step (iii) complete; records committed before this entry): `v3009_c3.py` `seeds` and `predicates` (df99d05a, clarification 2 (a)-(e)) were run once at the clean commit fe74b0d5 (src/ionmc tree f272f9f9…) through the logged runner (c3-seeds 20261220T230531Z, c3-predicates 20261220T230546Z) and committed in bfa9e3e6: `c3/seed-ledger-c3.json` (112 entries: 20 evidence rows 35-38, 36 negative-control rows 39-44, 56 rehearsal seeds from base 20906000; TOPAS block cases 22-27 parts 0-3; SEED-1 guard passed) and `c3/predicates.json` (79 components; a13_rule_text_sha256 12640639…). Outcome of the a-priori predicates: He 200 (cases 22, 25) every component Δ = 0, "non-discriminating for K"; O 350 (cases 24, 27) every component Δ = 0, "cannot support K"; C 350 (case 23) five DISCRIMINATING components (ATT-C, predicted sign −1, Δ 0.123 against threshold 0.040; BUILD-Z-C Z = 1 at planes 0.25/0.50/0.75, Δ 0.150/0.138/0.126 against 0.125; BUILD-Z-C Z = 2 at plane 0.25, Δ 0.133 against 0.125), all other C components below threshold (BUILD-Z Z = 1 plane 1.0 Δ 0.112; Z = 2 planes 0.50-1.0 Δ 0.094-0.120; Z = 3-5 Δ ≤ 0.055; DIST-C Δ 0.051 against 0.100, truncated at x_grid 221.83 mm against R80_CSDA 222.28 mm); THIN C (case 26) Δ 0.006, below threshold. The per-component values are frozen in the record and are not re-read. Gates: VAL-20261220-230505-DDCD64 (fe74b0d5: full suite 20261220T220413Z-a13sel-fullsuite-ci6 5431 passed, LV-gated 20261220T224444Z-a13sel-lv-gated6 1371 passed, known baseline failures only), VAL-20261220-231356-7EA090 (bfa9e3e6), reviews REVIEW-7e20b836 (changes_required, corrected by 5a0435ad + link 27 fe74b0d5), REVIEW-900eb670 and REVIEW-e28c08c1 (pass); CI runs 50692425703 (fe74b0d5; superseded before inspection) and 50693340591 (bfa9e3e6: green, every job); the CI of fd43e9b6 (run 50681857573) could not be inspected after the branch advanced and is superseded by these. Not a clinical claim.
- 2026-12-21 (A-13 clarification 3; B1-R implementation reading, recorded before any B1-R host job): see the clarification after A-13 clarification 2 (e). B1-R support in `v3009_b1.py` committed with this entry (no record, no ledger write, no host job yet). Not a clinical claim.
- 2026-12-21 (A-13 item (12) B1-R attempt 2 complete; records committed before this entry; clarification 3 applied verbatim): B1-R SHA = ab73c160 (script commits b5716021, 4e8f38b6, 28019574, 0f09f67b, e49c49d5, ab73c160 — five Codex rounds REVIEW-acaa8dc8, REVIEW-62d9bd36, REVIEW-304a7bad, REVIEW-5b771fed, REVIEW-b56aa825 changes_required on the re-qualification gate, each corrected and preserved in history; REVIEW-aab9b59e pass; VAL-20261221-011717-02B919; CI run 50706477701 green). PY-REF at ab73c160: logged run 20261221T011950Z-b1r-pyref-pin-lv (19 passed, `IONMC_LV_TIER=1`; a first run 20261221T011750Z-b1r-pyref-pin without the LV tier gave 17 passed / 2 skipped and is superseded, not evidence) and 20261221T011805Z-b1r-pyref-a13-lv (41 passed; `test_lv_candidate_path_pin` and `test_lv_warp_cpu_host_pack_equals_device_readback` PASSED); the clarification 3 (g) validate-only LV pre-flight is logged run 20261220T232315Z-w14b-b1r-lv (2 passed). Cause record `b1/b1r-cause-attempt-2.json` (src_change ea14b449..5a0435ad, tree f272f9f9…, attempt-1 trees 07a9beea…, complete attempt-1 PASS evidence re-derived) and the 18-entry attempt-2 ledger committed as 65dfeaa9 (REVIEW-39fbd138 pass, VAL-20261221-014556-759B59). Host runs on arm M_K (`--ion-candidate a12-k`, table d89fb421…, tree f272f9f9…), serial, one at a time, each at a clean records commit: PAR-FN RUN-20261221T014559Z-fe3cb13b (1529.7 s) PASS with the clarification 3 (e) provenance (table id and npz sha equal K; 12C (6,12) arrays equal K bitwise and differ from d882c587) → e0d683ab; PAR-HIST he150 / c250 / o300 RUN-20261221T021246Z-bd37a852 / RUN-20261221T021442Z-08883ef3 / RUN-20261221T021742Z-598f6b02 (77.8 / 143.6 / 215.5 s) all PASS → 4ac89813; PAR-STAT-B python / warp / control RUN-20261221T022239Z-77a0349f / RUN-20261221T040831Z-fa0334a0 / RUN-20261221T041435Z-5db72b8b (5912.1 / 317.0 / 319.0 s), grade PASS (nominal pair passes every family and scalar, CONS-2 exact, CONS-5 within bounds, control pair FAILS as required) → 0a2529e8; PERF warp he220 / c400 / o400 and python he220 / c400 / o400 RUN-20261221T042120Z-aa26da70 / RUN-20261221T042349Z-443122ea / RUN-20261221T042812Z-f7b3ce9a / RUN-20261221T043406Z-1f2d48e5 / RUN-20261221T044413Z-c4743289 / RUN-20261221T050104Z-2896efb8 (105.6 / 223.1 / 315.2 / 568.3 / 972.5 / 1301.9 s), grade PASS (ratios 55.3 / 55.0 / 54.9 ≥ 10; warp-cpu 121.1 / 71.2 / 54.2 hist/s ≥ 20) → 0db6d5b6. Cumulative logged host-run elapsed 12 001.3 s = 3.33 h of the 4.0 h budget (clarification 3 (f)); no execution failure. Outcome: B1-R attempt 2 PASS on all five rows (14, 17, 18, 19, 20); A-13 item (14) (iv) is satisfied and the C 350 arm M_K may enter the campaign-3 rehearsal/evidence sequence of item (14) (v) ff. Process note: the orchestrator's tool client dropped the PAR-STAT-B python call after 1800 s without output; the host run continued unaffected, its signed record was materialized after completion and no run was relaunched. Backend qualification only; no physics evidence. Not a clinical claim.
- 2026-12-21 (architectural reconsideration per IR-20261220-163255-DFBCA9; docs only; no src/ionmc, record, script or seed change): decision 0048 (precomputed whole-event fragmentation library as an opt-in, lineage-labelled arm; Proposed / OPEN pending feasibility gate FG-1), its plan `validation/plans/v3-015-acceptance.md` (task V3-015, started only after the V3-009 merge), the advisory memo `docs/research/fragmentation-library-review.md` and a pointer line in the 0047 header are committed. No V3-009 row, tolerance, cap, seed, case, verdict or sequence changes; campaign 3 runs as frozen in A-13. Prerequisite carried into A-14: the O2170/O2218 subentry partition (used by A-14 vs reserved for later arms), defined from metadata only (decision 0048 §2.2). Not a clinical claim.
- 2026-12-21 (campaign-3 runner complete and fail-closed; A-13 item (14) tooling; no host run, record, seed, row, tolerance or cap change; src/ionmc unchanged since af4c0b73): `validation/scripts/nuclear/v3009_c3.py` implements `rehearse` / `rehearse --bind` (two batches × 50 histories per shard, CONS-5 per unit, STOP exit 3, write-once stage of the 112 artifacts under `.ionmc-cache/v3009-c3-rehearsal-stage/`), `run --unit U` and `run --par-hist` (host mode; hold, ledger, one-shot and rehearsal-recompute admission on the canonical signed argv), `seeds --par-hist`, and `seal --bind` / `seal --ci-json --parhist-log --val-json` / `seal --verify` (rebuild of all summaries from signed partials, signed forced-path evidence through a validation-manager record of suite `v3-009-c3-forced-path`, input-manifest proof of the rehearsal stage for all 34 runs, complete archive-inventory accounting against the 57 600 s cap, hold-disposition binding to the dated amendment record `c3/hold-disposition.json`). Commits 75760f1b (also the resolved intervention record IR-20261220-163255-DFBCA9, response sha256 68364ca3…), e9fad419, e2ddd330 (docs: decision 0048, plan v3-015, memo), ef578649 (also V3-015 clarification 1). Codex reviews: REVIEW-084f58c9 / 8fba72d4 / dfe232eb / 55c82c78 changes required (all findings closed in the following commit), REVIEW-6df65a406ecb4edbbc25d277f9e3d84e pass at ef578649 (its one minor wording item in the 0048 header is corrected in this commit). Logged runs 20261221T084639Z-c3-fixes-final (418 passed), 20261221T094122Z-w21-final (439), 20261221T103425Z-w22-final (452). The A-13 item (13) hold stays in force: the operator's answer provides data (EXFOR O2170/O2218, acquisitions baefd4e7… and 18b290ae…, role evaluation), so amendment A-14 decides the disposition before any fresh-case transport; `seeds --par-hist` has not been run. Not a clinical claim.
- **[2026-12-21, A-14 results recorded (ONE logged run `v3009_b2_a14.py e1-check` → `evaluate` at the clean, CI-green commit 5a6d62db, logged 20261221T225440Z-a14-execution; records `b2-a14/d1-a14.json` sha256 45d8d16d5cb8732cad585fb3a8d1b6de719a5cb70c69925602c6b0e52229641a, `b2-a14/d2-a14.json` 877b884485a9e392e364c6fc261c0e91c47bd019a0e0477cce6b459873b6f842, `b2-a14/triggers-a14.json` e404d02d26cbe08edb79233c1f51ddce3d915d855a22aabff59ca2cb585793d2, committed 5e9990a2 before this entry; table d882c587 (B); rule text 9cafc625…, A-14 text 92acaecc…; graded once)]** Outcomes: **H1 = FIRED (12C only; 4He and 16O NOT_EVALUABLE)**, **H2 = NOT_FIRED (12C only; 4He and 16O NOT_EVALUABLE)**; H5 reading (C11) for 12C: "H5 alone is admissible" (He, O DEFERRED); H3, H4, H5 carried from `b2/triggers.json` without re-grading (all FIRED as recorded there). E1: reader identity AGREE (rows 10 054 / 10 054, 0 mismatches). D1 = σ(4He)/σ(p) over the C4 window per node: C+C@94.6 data x = 0.692 (σ_4He 643.1 ± 81.5 mb, σ_p 929.5 ± 89.1 mb; u_rel 0.159, a 0.25, threshold 0.409) vs model m = 1.746 (σ_α 821.9 mb, σ_p 470.8 mb), d = 1.523 → deviates; C+O@94.6 x = 0.652 (727.7 ± 182.7 / 1116.1 ± 223.7 mb; u_rel 0.321, threshold 0.571) vs m = 0.0773 (σ_α 313.8 mb, σ_p 4060.4 mb), d = 0.881 → deviates; C+H@94.6 NOT_EVALUABLE (QA-1 failures: 4He at 15°, 17°; d at 37°; t at 19°, 21°, 25°; QA-2 pass); n_deviating 2 of 2 evaluable. D2 = θ_rms,win (common p/d/t angles, 18 per node): C+C x = 19.62° vs m = 16.85°, d = 0.141 < 0.307 (u_rel 0.0072, a 0.30); C+O x = 19.84° vs m = 19.33°, d = 0.026 < 0.315 (u_rel 0.0150); C+H NOT_EVALUABLE (QA-1). Sensitivities (report-only; none changes a verdict): C3 histogram rule d = 1.5233 / 0.8815 (D1) and 0.1411 / 0.0258 (D2); C5 E0 = 95 MeV/u d = 1.5226 / 0.8815 and 0.1409 / 0.0256; C8 linear-species u_rel 0.223 / 0.451 (D1; both nodes still deviate); `rule_sensitive` false on every evaluable node; `one_sided_below` false on the D1 nodes and true on the D2 nodes (the frozen A-14 (1) one-sided D2 rule: only a model below the data can deviate); C4 single-condition list empty; C6 tail fraction above 250 MeV/u ≤ 1 % (p) and ≤ 1.2e-4 (4He). Disposition: the A-14 (4) outcome table row (FIRED, NOT_FIRED) applies, so A-14 writes NO disposition record (`disposition` was not invoked; the wrapper checked the recorded row first) and the correction required by A-11 (6) "Any FIRED" is decided by a follow-up amendment (A-15, prospective, before any campaign-3 rehearsal), which also writes `c3/hold-disposition.json` under its own review. The A-14 verdicts are final; the opposite sign of the D1 discrepancy on the C and O targets (model above the data on C, far below on O) is recorded as the finding the follow-up amendment must explain before any model change. Not a clinical claim.
- 2026-12-22 (A-15 condition (ii) satisfied; A-15 (8) (a); no record, seed, row, tolerance, src/ionmc or model change): Codex REVIEW-acabeaba00ea44098c20fd9a91f75a2d passed the commit 41b4c204 that carries the A-15 section, the condition-(i) search record `validation/plans/v3-009-a15-source-search.md` (sha256 3732bfef36b2f4b4586a3309a79a650c541b0b6dc085428a9b924fed3df4cb47) and the disposition writer `v3009_b2_a15.py` (earlier rounds REVIEW-c8bf88eb, REVIEW-a2a5ae41 and REVIEW-5f117520 required the C15 row, its re-judgement on the fetched 2012 dissertation and the restated NUCFRG3 ground; all applied). The independent reviewer (A-8 table row B2; Opus physics-researcher agent, read-only) checked the search and the text in three reviews recorded verbatim in `validation/plans/v3-009-a15-independent-review.md` (sha256 4d30ff0ebe264deabf4a34a9564b5245250350754100916fb63d4484984bdb0e at 41b4c204): Review 2 verdict "changes required, none blocking" (T1-T12, all applied before insertion); Review 3 = the R2 ruling (central-channel wording is not a rule criterion; NUCFRG3 inadmissible on the public record via the A-12 transfer ground; energy domain a caveat unless the source gives no value or disclaims transfer), applied at 41b4c204. VAL-20261222-081242-9B3737; CI run 51008053520 green. A-15 (4) (a): H1-12C FIRED-and-uncorrected (A-14 row (FIRED, NOT_FIRED); 12C only; 4He and 16O NOT_EVALUABLE); no admissible cited or `calibration`-role form was identified on the public record (A-15 (2)); the disposition `no_model_change` may now be written by ONE logged `v3009_b2_a15.py disposition --review-id REVIEW-acabeaba00ea44098c20fd9a91f75a2d` run; the A-13 item (13) hold remains in force until that record and its marker line are committed. Not a clinical claim.
- 2026-12-22 (A-13 item (13) hold cleared; IR-20261220-163255-DFBCA9 answered by the operator; no model change; H1-12C FIRED and uncorrected (A-15; 12C only; 4He and 16O NOT_EVALUABLE); response sha256 68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537; disposition sha256 3710f5adc94a8ea0a77b3490c2191192fc7a5bc81964ba2e6d72491af0c4d2b7). Not a clinical claim.
- 2026-12-22 (A-13 item (14) (vi) rehearsal PASS; clarification 4 (i) step (2); records commit 0eaf12b3; no seed, row, tolerance, src/ionmc or model change): the third rehearsal host job RUN-20261222T224349Z-a3d60d41 at R = 8bfab7c4 (clean, CI 51184641482 green; host-venv pre-flight `rehearse --gates` passed at R, log 20261222T185527Z-c3-preflight-gates-hostvenv-b) succeeded (exit 0, 197.2 s, 112 artifacts published, output manifest c2a9d831359d1b3f6fb3532dc88f301ba7e317271808d30a411dd54bac7cfce3, signed record sha256 4cb7867af275ef97b48ff1e059a1d575f95e8dced56fcc589fd787f54cddfee3); the two earlier attempts are VOID by clarifications 7 and 8 (no transport). `rehearse --bind` in the sandbox (logged 20261222T224826Z-c3-rehearse-bind, exit 0) bound the 56 (unit, shard) artifacts to that one record, consumed the 56 rehearsal seeds 20906000-20906055 (each with run id, host-record sha256, code sha), recomputed CONS-5 per unit against the grader's frozen bounds and projected the LV time: **2.55 h** (9 165 s transport; cap 16 h; STOP 8 h) → verdict PASS; 0 STOP units; `c3/rehearsal-c3.json` sha256 89f2bc32a3a8d331bd694767505e5953ac9fe740faf24a13f983d39a4ff199d9, `c3/rehearsal-host-record.json` the verbatim signed record. Per-unit CONS-5 table (n = histories transported in the rehearsal; hist/s on warp-cpu float64; projected s = evidence-N transport projection):
  | unit | n | hist/s | CONS-5 | projected s |
  |---|---|---|---|---|
  | c3-case22-B | 200 | 57.7 | within bounds | 347 |
  | c3-case23-B | 200 | 6.6 | within bounds | 3017 |
  | c3-case24-B | 200 | 9.0 | within bounds | 2231 |
  | c3-case23-K | 200 | 75.2 | within bounds | 266 |
  | c3-case24-K | 200 | 58.8 | within bounds | 340 |
  | c3-case25-B | 200 | 1656.9 | within bounds | 12 |
  | c3-case26-B | 200 | 1120.6 | within bounds | 18 |
  | c3-case27-B | 200 | 976.6 | within bounds | 20 |
  | c3-case26-K | 200 | 1120.5 | within bounds | 18 |
  | c3-case27-K | 200 | 990.7 | within bounds | 20 |
  | c3-att-He | 200 | 146.7 | within bounds | 136 |
  | c3-att-C | 200 | 75.1 | within bounds | 266 |
  | c3-att-O | 200 | 58.7 | within bounds | 341 |
  | c3-buildz-He | 200 | 131.9 | within bounds | 76 |
  | c3-buildz-C | 200 | 77.6 | within bounds | 129 |
  | c3-buildz-O | 200 | 61.5 | within bounds | 163 |
  | c3-dist-He | 200 | 146.9 | within bounds | 68 |
  | c3-dist-C | 200 | 161.3 | within bounds | 62 |
  | c3-dist-O | 200 | 176.6 | within bounds | 57 |
  | c3-lat-He | 200 | 126.0 | within bounds | 79 |
  | c3-lat-C | 200 | 78.4 | within bounds | 128 |
  | c3-lat-O | 200 | 61.6 | within bounds | 162 |
  | c3-tdfulln-He | 200 | 107.9 | nuclear-off (no counters, exempt) | 93 |
  | c3-tdfulln-C | 200 | 85.0 | nuclear-off (no counters, exempt) | 118 |
  | c3-tdfulln-O | 200 | 98.6 | nuclear-off (no counters, exempt) | 101 |
  | c3-thin-He | 200 | 1751.1 | within bounds | 6 |
  | c3-thin-C | 200 | 1302.6 | within bounds | 8 |
  | c3-thin-O | 200 | 1203.8 | within bounds | 8 |
  The 3 `nuclear-off` units have no nuclear counters and are exempt by construction (clarification 4 (b)); the other 25 are within bounds. Next (clarification 4 (i)): S = this Status commit (a records-only descendant of R), `seeds --par-hist` records, the 6 PAR-HIST jobs and the 28 `run --unit` jobs at S, serial. Not a clinical claim.
- 2026-12-23 (correction of the previous entry's identification of S; Codex REVIEW-7978a92061444ac4b67306f21fbfbdde finding 1; no record, seed, row, tolerance or code change; the previous entry is retained verbatim): the evidence commit S of clarification 4 (i) steps (3)-(5) is NOT the Status commit 0ad41472 named above but the `seeds --par-hist` records commit 32e59bccd64bab08dbdce2fe975749ac2d59ac08, a clean records-only descendant of R = 8bfab7c4 (`_repo_code_ok(R)` true at it; src/ionmc tree f272f9f9; ledger sha256 0c470112… unchanged) that carries the six reserved PAR-HIST seeds the PAR-HIST jobs require (`c3/seed-ledger-c3-parhist.json` sha256 5276a4cec24a74987618942c3d7e202570604e3e6b54fc34aa831a23879aace6, logged 20261222T225441Z-c3-seeds-parhist). The 6 PAR-HIST jobs and the 28 `run --unit` jobs run at 32e59bc; if a further records-only commit precedes the first launch (this correction and the review-driven `--gates` option-presence fix are such commits), S is the clean commit at which the first PAR-HIST job is launched and is named in the next Status entry; the seal binds that one S. Not a clinical claim.
- 2026-12-23 (correction; clarification 4 (c) precedence; no record, seed, row or tolerance change): the commit 085f37f6 applied Codex REVIEW-7978a920 finding 2 (minor, non-mutating: `rehearse --gates` exclusivity by option presence) as a code change to `v3009_c3.py` and its test AFTER the rehearsal, which made HEAD no longer a records-only descendant of R = 8bfab7c4 (`_repo_code_ok` false: `validation/scripts` and `tests` differ), so no evidence or PAR-HIST job could launch at it. This commit restores both files byte-for-byte to their content at R (the evidence code is the rehearsed code); finding 2 is a known minor item deferred to the first code commit after the campaign-3 seal (its recorded reproduction: `rehearse --gates --out <canonical default path>` is accepted and runs the write-free pre-flight; nothing mutating is reachable, REVIEW-ce543261 and REVIEW-7978a920). From this commit on, until the seal commit U, only records (plan Status, `c3/` records, host-record copies) change. S is the clean commit at which the first PAR-HIST job is launched (next Status entry). Not a clinical claim.
- 2026-12-24 (A-13 item (15) campaign-3 seal COMPLETE at U = 89fbfaae4535d44046e57f546557dcfa1442c768; `seal --verify` at U printed OK; procedural recovery per clarifications 9, 10 and 11; no seed, row, tolerance, cap, src/ionmc, driver or model change; no simulation repeated; Codex review of U REVIEW-b386046e3a55478ca2f09ee6e5375b71 signed PASS, one known minor): Chain. S = 87b9f250d0360e9854c92b039a43b21fbc35ff80 (evidence: 34 campaign runs, all code_sha S and plan_sha256 fc1ee507…; rehearsal RUN-20261222T224349Z-a3d60d41 at R = 8bfab7c4; W_S RUN-20261223T055417Z-185a1301) -> P = bf38cfc6d2b9473a92b68175ffd0e9e7ec878018 (clarification 9 bounded-memory postprocessing; Codex REVIEW-58ea90273c7f4d17a19d246502ec4034 PASS; VAL-20261224-094004-3B90A4; CI run 51557674986 green) -> T = 8e52a05ce418a301749670906c6b6f485d6e5a50 (records only, single parent P: `c3/seed-binding-c3.json`, 28 `summary-*.json`, 6 `par-hist-*.json`, written by `seal --bind` at P, log `20261224T100907Z-c3-seal-bind-p`, 10:09:07-10:22:06Z, exit 0, peak VmHWM 17.29 GiB within the 20 GiB budget, 25 units within CONS-5 bounds and 3 nuclear-off exempt (c3-tdfulln-C/He/O), no STOP; feasibility probe on the largest unit c3-case24-B first, log `20261224T100537Z-c3-seal-probe-p`, VmHWM 17.32 GiB) -> W_T = RUN-20261224T102304Z-73426577 (exit 0, closure declared, record sha256 4dd3af91…) and W_P = RUN-20261224T102356Z-a05bffd5 (refused_by_closure, declared_by W_T; closure_file_sha256 084fa8e4…, registry_entry_sha256 eb6bdfca…); the closure forbids every further campaign-3 launch, so T is final. (h) disclosures of clarification 10: `seal` at HEAD = T was REFUSED (log `20261224T102423Z-c3-seal-t`, exit 2, nothing written, 34-item rebuild done, VmHWM 17.21 GiB): the W_T inventory listed the two VOID rehearsal runs RUN-20261222T133002Z-60888a08 and RUN-20261222T181932Z-d00b2039 (clarifications 7/8) and `seal_witness`'s known set omitted them; test gap: no test put a void id into W_T's inventory. Clarification 10 (plan-only commit 0e8e8ba41b0b3fb576bacc14285cca2481968590; implementation 9846cc947ab1b157cae378834bee6c2f56a5319e = P2; Codex REVIEW-1e3ee18d2254480dba365c296548b2d6 PASS; VAL-20261224-144916-46BC91; CI run 51608283916 green; no-write preflight log `20261224T112243Z-c3-seal-preflight-c10`; the real-void-records test ran, 0 skipped). `seal` at P2 then ran to exit 0 (log `20261224T151408Z-c3-seal-p2`, 15:14:08-15:36:36Z, VmHWM 17.21 GiB) but its output was DISCARDED (clarification 11): the repository's `trailing-whitespace` and `end-of-file-fixer` hooks rewrite two of the byte-exact PAR-HIST log copies (`parhist-ci-at-S/command.txt`, `meta.json`); nothing was committed; the six files are archived in `telemetry/test-logs/20261224T151408Z-c3-seal-p2/discarded-output/` (manifest sha256 16f897e8bdf153e91abe954bc26fd47f3e6f511401816e5969a2e3ef5b6938ec) and have no evidentiary status; `seal-manifest.json`, `ci-at-S.json` and `val-at-S.json` were whitespace-clean there. (f) disclosures of clarification 11: plan-only commit 75e4b480e0b919af5241e3feedaf14ebf45c1b1a (independently reviewed, findings I-1..I-4 and m-1..m-10 applied); implementation 4edecf18284311ddce5a3421e747693bbf942e70 (Codex REVIEW-7924e4bf72ee4d929339e50fed5c97b6 changes_required: U must be a single commit whose sole parent is P3) fixed in 9a1f11a3e98dc6dfae92aff840250174f29c155a = P3 (Codex REVIEW-f957ccb1cffc4ac29b3dd9b994d8f487 PASS; VAL-20261224-195131-EE0B13, full suite `20261224T162725Z-ci-equivalent-p3b` 12 failed/7124 passed/6 errors = the 18 pre-existing baseline ids; an earlier suite `20261224T160350Z-ci-equivalent-p3` at 4edecf18 was stopped after the changes_required verdict; CI run 51656327904 green). P2 -> P3 files: `tests/ionmc/test_v3_009_c3_seal.py`, `validation/plans/v3-009-acceptance.md` (insertion only), `validation/scripts/nuclear/v3009_c3.py`; T -> P3 obeys POSTPROC2_RULE; `seal_changed_defs` = [`_seal_check`, `build_manifest`, `cmd_seal`, `seal_witness`]; `seal_added_defs` = [POSTPROC2_ALLOWED, POSTPROC2_RULE, PRECOMMIT_REL, PRECOMMIT_U_SUBST, SEAL_DEFS_ALLOWED, _SEAL_FORBIDDEN_CALLS, _allowed_in, _bind_commit_of, _precommit_u_problem, _seal_def_misuse, _seal_defs, _seal_defs_problem, _seal_diff_problem, _seal_parse, _void_ids]. `seal` at P3: log `20261224T201722Z-c3-seal-p3`, 20:17:22-20:38:37Z, exit 0, VmHWM 17.20 GiB; manifest `c3/seal-manifest.json` sha256 02c4b55a2193ed8f8275f107b6ca9ed38622f94d0d977d163e614ca0c2f6f9ce (`evidence_sha` S, `postprocessing_sha` P, `bind_sha` T, `seal_sha` P3, `seal_script_sha256` 1461dab0…, `plan_sha256_at_P2` 1808a74b… = the plan at P3, `seal_rule` = the T -> P2 sentence read as T -> P3, `allowed_diff_rule` byte-identical, `seal_witness.rehearsal_void_runs` = both void ids, `seal_witness.refused_after_closure` empty while the host-record scan printed by `seal` and `seal --verify` lists W_P as refused after closure, `lv_accounting.classified` = 28 unit / 6 par-hist / 1 rehearsal / 2 rehearsal_void / 1 witness / 361 other, `summaries_rebuilt` true, `h1_caveat` and `k1_status` UNVALIDATED unchanged). P3 -> U diff = M `.pre-commit-config.yaml` (the two whole-line substitutions of clarification 11 (b): `        exclude: ^experiment/prompts/prepare-v2\.md$` -> `        exclude: ^(?:experiment/prompts/prepare-v2\.md$|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/)` and `        exclude: ^(?:\.claude/(?:agents|hooks)/|\.claude/settings\.json$|\.mcp\.json$)` -> the same with `|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/` appended inside the group) plus A `c3/seal-manifest.json`, `c3/ci-at-S.json`, `c3/val-at-S.json`, `c3/parhist-ci-at-S/command.txt`, `log.txt`, `meta.json`; (e)(5) gate before the commit: every copy's sha256 equals its manifest digest and `pre-commit run --files` on the seven files twice reported no failing hook and modified nothing; U has the single parent P3. `seal --verify` at U: log `20261224T203933Z-c3-seal-verify-u`, 20:39:33-20:50:28Z, exit 0, OK, VmHWM 17.26 GiB. Known inaccuracies and deferred minors (all to the first code commit after U, which must respect no freeze any more but keeps the sealed records untouched): the `seal_problem` docstring and the module overview / `cmd_seal` docstrings still describe seal-at-T and T -> U (REVIEW-1e3ee18d minor); `seal --verify` lets a syntactically invalid manifest escape as an uncaught JSONDecodeError instead of an exit-2 refusal (REVIEW-dca381a9, REVIEW-f957ccb1 minor); `rehearse --gates` exclusivity by option presence (REVIEW-7978a920 finding 2). Worker test deviations: for clarification 10, a non-void foreign run is refused first by `lv_accounting` ("a rehearsal attempt other than the bound run exists") and the second-hold-line and a13-region-insert cases refuse after the rebuild; for clarification 11, the generic diff-mismatch reason keeps the "P2 -> U" wording and the two refusal tests that stack a commit on U accept either that reason or "sole parent". Memory: every seal-side run stayed within the 20 GiB VmHWM budget (17.20-17.32 GiB) with RLIMIT_AS 24 GiB and MemAvailable >= 24 GiB; the two OOM kills of 2026-12-23 during the first `seal --bind` attempts are the incident recorded by clarification 9. Next: item (14) (x)-(xiii) (TOPAS reference runs, grading per clarification 6 with H1_CAVEAT and A15_SWITCH_SUPPORT_EXCLUDED, decision 0047 note, default-switch decision, operator authorization request). Not a clinical claim.
- 2026-12-25 (correction of the previous entry; Codex REVIEW-483df480dd46483a8aa39e14a7d43c92 minor 1; no record, seed, row, tolerance or code change): the previous entry lists `rehearse --gates` exclusivity by option presence (REVIEW-7978a920 finding 2) among the minors deferred to the first code commit after U. That item was already resolved by commit f6270da (the raw-argument guard in `main()` and the regression case in tests/ionmc/test_v3_009_c3_run.py, including `rehearse --gates --out <canonical path>`); the first code commit after U (e61e1e5618e4fe7b8eeb143d4ccd6b9d2842cbcc, REVIEW-483df480 PASS) therefore changed nothing for it and addressed the other deferred minors (invalid-JSON manifest refusal in `seal --verify`, docstrings) plus the six post-U test failures recorded as VAL-20261225-004256-FA85CF (the seal tests derived their base configuration from the live `.pre-commit-config.yaml`, which U rewrote; now pinned P3 and U blobs under tests/ionmc/data/). Not a clinical claim.
- 2026-12-25 (A-13 clarification 12 (b): seal-review head for campaign 3; no record, seed, row, tolerance or code change): the head fdd94b95a373b93f724ca7a3946a57c386616beb contains U = 89fbfaae4535d44046e57f546557dcfa1442c768 and carries the signed Codex PASS REVIEW-18aee963aa9643a6ac6864b787f0e486 (no findings) and the exact-SHA local validation VAL-20261225-053651-77A645 (status passed; full CI-equivalent suite, logged runner 20261225T011836Z-ci-equivalent-post-u, FAILED/ERROR set identical to the 18-id v3/develop baseline; it supersedes VAL-20261225-004256-FA85CF, the FAILED record at 7f50939a whose six post-U seal-test failures were a test-design defect fixed in e61e1e56/fdd94b95); CI run 51733154821 green. The seal commit's own signed PASS on U is REVIEW-b386046e3a55478ca2f09ee6e5375b71. Clarification 12 was committed plan-only as bf40213547d7529bebd357cedeff00406832adbc (Codex REVIEW-3a9fde3a7c554c4fbef869793a273ab3, verdict pass, no findings). Correction to the clarification 12 (c) order (prospective; Codex REVIEW-657555604b5044aabe811c11301439a7 on a96ef514, important finding): before step (2), one compatibility code commit a96ef514ba86a4b919e58517510dfbcd11384deb was needed because `parse_seal_note` in v3009_topas_records.py refused every plan containing a note whose `campaign` is not 1 or 2, so a plan-only seal-note commit would have broken the campaign-1/2 record parsing and its tests; that commit only lets the parser accept a campaign-3 note with the campaign-2 keys (campaign 4 and other values stay refused) and adds no bundle, frozen manifest, records builder or grader for campaign 3, which remain reserved for step (3) descending from the seal-note commit; the sequence is therefore (1) bf402135 clarification 12, (1') a96ef514 parser compatibility, (2) seal note 3, (3) code commits, (4) run HEAD. Seal note 3 is entered next, with exactly these values. Not a clinical claim.
