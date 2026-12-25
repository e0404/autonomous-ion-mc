# V3-009 Phase B2 (plan A-8 section (g), amendment A-11)

`data/`: hand transcriptions of the held-out literature tables frozen by A-11 (F0), one JSON per source
(schema `ionmc-v3009-b2-transcription-1`): S1 Dudouet 2013 (acquisition sha256 a35073d4…), S2 Dudouet 2014
(53fb966f…), S3 Zeitlin 2007 (043f598f…), S4 Zeitlin 2011 (ec18b11e…). Each file is reader A's transcription with a `second_read` block; both original readings are preserved under
`data/second-read/reader-A/` and `data/second-read/reader-B/`, and `data/second-read/compare_identity.py` re-runs the
check: every numeric row is matched by its FULL identity (table, projectile, target, energy, quantity, species or
fragment or Z category, angle, acceptance) after the recorded label normalisation and must hold the identical
(value, unc); result in `second-read/identity-result.json` (S1 242, S2 16, S3 124, S4 40 rows; 0 unmatched, 0
differences). Values are copied as printed; `value_text` keeps the printed cell where it was re-scaled. Neither reader saw any model or TOPAS value. Horst 2019 (S5) is not
held-out (same experiment as the calibration-role EXFOR O2441) and is not transcribed here. The 16O H-target rows
of S4 are reserved (A-11 R4 split) and were not transcribed. The S1/S2 tables are energy-integrated: the KE/u > T_mid cut of D1/D2 cannot be applied to them (A-11 review
correction 2), so they feed report-only values, not triggers. No field is named `source`.

Diagnostic records `d1.json` … `triggers.json` (schema `ionmc-v3009-b2-diag-1`) follow in later records-only
commits. Not a clinical claim.

## Diagnostics script (A-11 sequence step 4)

`validation/scripts/nuclear/v3009_b2.py` (tests: `tests/ionmc/test_v3_009_b2.py`, synthetic only) writes the
records here, each with schema `ionmc-v3009-b2-diag-1`, code_sha, src_ionmc_tree, scripts_tree_sha256, table_id,
data_acquisitions, seed family `b2diag` with its seeds, rule_text_sha256 (A-11 header to the end of item (9)), nodes,
values and the outcome per (hypothesis, projectile). Every subcommand refuses a tree that is dirty outside the B2 record set (exit 2) and takes
`--out validation/results/nuclear/v3-009/b2`:

- `d1` -> `d1.json` (H1: exact table expectation, sum rules, continuity, MC check, report-only 12C alpha/p and
  16O Table XI categories; NOT_EVALUABLE for every projectile);
- `d2` -> `d2.json` (H2: local booking, report-only fast Z = 1 and theta_rms,win; NOT_EVALUABLE for every
  projectile);
- `d3b`, `d3c`, `d3` -> `d3.json` (H3: sigma(Z_F); trigger on S4 Table VII only, S3 rows report-only per
  A-11 clarification 2 (3); the D3(c) self-check; the sections are merged into one record);
- `d4` -> `d4.json` (H4: sigma_cc interval against S3 / S4 Table III; ordering check);
- `d3a --qual6-reproduction <json>` -> `d3a.json` (the canonical blind D3(a) audit `data/d3a-audit.json`,
  bound to its committed sha256, and the QUAL-6 reproduction re-run and compared; with the sha256 of
  `nucfrg2-equations.md`, `ion_partition.py` and both input files);
- `triggers` -> `triggers.json` (refuses without `d3a.json`; folds D3(a) into H3) (hypothesis status per item (6); NOT_EVALUABLE for every projectile is
  UNDETERMINED; H5 is PENDING_D5 until `d5.json` exists).

A DEFECT STOP (sum rules, D3(c)) writes the record with status `DEFECT_STOP` and exits 3; it is never a trigger.
Not a clinical claim.

`seeds` writes `seed-ledger.json` (family `b2diag`, base 30092000; D1 30092100-30092108, D2 30092200-30092202, D5b
30092510/520/530) after the SEED-1-style collision guard against the frag9 and perfcal1 ledgers and the TOPAS base
range; `d1`/`d2` refuse unlisted seeds and mark theirs consumed. Order (A-11 clarification 2 (1)): all records
of one evaluation are generated at one committed code_sha, `seeds` → `d1` → `d2` → `d3` → `d4` → `d3a` →
`triggers` (the tree may be dirty only in the B2 record set `seed-ledger.json`, `d1.json`, `d2.json`, `d3.json`,
`d3a.json`, `d4.json`, `triggers.json`), then committed together in one records commit.
Not a clinical claim.

## D5a: attempt 1 (FAIL, final) and attempt 2 (A-11 DEFECT STOP amendment D5a-1)

`d5a.json` is the attempt-1 record of the full frozen D5a run (run_id `d5a-94dd21e7-20261220T094312Z`, seeds
30092500-30092502, status FAIL): committed as produced, never edited and never re-graded; its sha256 is pinned in
`v3009_b2.py` (`D5A_ATTEMPT1_SHA256`) and it is never accepted as D5a evidence. After the amendment (guard of the
nuclear-arm depth proxy replaced by (b'1)-(b'4); every other check kept) the attempt-2 sequence, each step a logged
run at the committed amendment SHA (no step edits a record by hand), is:

1. `seeds --out validation/results/nuclear/v3-009/b2` appends the three planned attempt-2 entries (seeds
   30092503/30092504/30092505, purpose D5a, `attempt: 2`; the 18 existing entries stay byte-identical, the
   `attempt` key exists only on the new entries);
2. `seeds --consume-failed-d5a` binds the attempt-1 seeds 30092500-30092502 to the attempt-1 run_id in the ledger;
   it checks the pinned sha256 of `d5a.json`, run_id, status FAIL, evidence true, `ledger_consumed` false, the
   seeds, and that the three entries are still planned with run_id null (refused otherwise);
3. `d5a --attempt 2 --out validation/results/nuclear/v3-009/b2/d5a-2.json` (full run, LV tier): refused unless
   step 2 is done, the record name is `d5a-2.json` and absent, and the attempt-2 seeds are unconsumed; every full
   run consumes its seeds under its run_id whatever its status (before the record is written), so a re-run with
   consumed seeds is refused; the record carries `attempt` 2, `supersedes_fail_run_id` and the guard rule;
4. `triggers` takes D5a evidence only from a PASS `d5a-2.json` that is the frozen attempt-2 configuration under
   the amended guard, requires `d5a.json` to be the pinned attempt-1 FAIL record, the attempt-1 seeds consumed
   under the attempt-1 run_id and the attempt-2 seeds under the `d5a-2.json` run_id, and writes both run_ids into
   `triggers.json` (`d5a_attempt1_run_id`, `d5a_run_id`).

`d5a-2.json` is the attempt-2 record (run_id `d5a-bf6bae35-20261220T113637Z`, seeds 30092503-30092505, status
PASS, `evidence` true, `ledger_consumed` true, `supersedes_fail_run_id` = the attempt-1 run_id), generated at
bf6bae35 by step 3 (logged run 20261220T113637Z-d5a2-full, exit 0, wall 7429 s) and committed as produced in
a44f5167; steps 1 and 2 were the logged runs 20261220T113625Z-d5a2-seeds and 20261220T113625Z-d5a2-consume-failed
at the same SHA. The amended nuclear-arm guard (b'1)-(b'4), every exact check and the unchanged tau-arm proxy
passed (details in the plan's Status entry of 2026-12-20, "D5a attempt 2 PASS recorded"). Step 4 (`triggers`)
runs only after the D5b record exists; until then H5 stays PENDING_D5.

Both `d5a.json` (FAIL, final) and `d5a-2.json` (PASS) are part of the B2 record set. Not a clinical claim.

D5b collection (A-11 clarification 5): the host runner binds fresh, empty `validation/generated` and
`benchmarks/generated` directories into every host job, so the first collection host job
RUN-20261220T151615Z-d0c389ef (campaign SHA 942e4d7f) refused with "published outputs of
RUN-20261220T143101Z-7a4f404c are missing" (exit 1, no output manifest, nothing written). That run is a void
collection attempt: it is listed in `d5.json` `void_collections` (run id, record digest, SHA, exit code, stderr
sha256, start time) and re-verified by `d5b-seal` and `triggers`. Before the real collection the sandbox copies the
published outputs of the attempts to `.ionmc-cache/v3009-d5b-generated/` (recorded as `published_input_root`; every
file is still verified against the signed `output_manifest_sha256`); the collection host job runs at the later
collection SHA C (`collect_code_sha` in `d5.json`, `collect_sha` in `d5-collect-run.json`, same `src/ionmc` tree)
while the attempts and the witness stay at 942e4d7f. Not a clinical claim.

## D5b campaign, collection records and triggers with D5

D5b ran at the campaign SHA 942e4d7f (2026-12-20) as six host attempts in the frozen order (he/tau, he/nuclear,
c/tau, c/nuclear, o/tau, o/nuclear; n 500, B 10, seeds 30092510/520/530), cumulative wall 2363.6 s of the 3600 s
budget, no time-out; witness RUN-20261220T151417Z-bdde82d6. After the void collection attempt described above,
the collection run RUN-20261220T161042Z-3bfcce5e at the collection SHA e0493b73 (exit 0) read the input snapshot
`.ionmc-cache/v3009-d5b-generated`. Not a clinical claim.

Records written by `d5b-seal --collect-run-id RUN-20261220T161042Z-3bfcce5e` (logged 20261220T161143Z-d5b-seal,
exit 0) and committed as produced in 27ea6821:

- `d5.json`: run_id `d5-e0493b73-20261220T161123Z`, status OK, `code_sha` 942e4d7f, `collect_code_sha`
  e0493b73, cases present c/he/o, `ledger_complete` true, `void_collections` = [RUN-20261220T151615Z-d0c389ef];
- `seed-ledger.json`: the D5b entries 30092510/520/530 are now consumed under the `d5.json` run_id;
- `d5-collect-run.json`: the collection run record (output manifest eeba0193…, inventory 347 runs including the
  void collection).

`triggers.json` was regenerated with D5 (logged 20261220T161223Z-triggers, exit 0) and committed in 93ff06aa.
Hypothesis status: H1 UNDETERMINED and H2 UNDETERMINED (NOT_EVALUABLE per ion), H3 FIRED (C, He, O), H4 FIRED
(C, O; He NOT_EVALUABLE), H5 FIRED (C, He, O). H5 detail: r_k resolved (> 3 SE) at 4 planes for C and He and at 3
planes for O, observable (A) agreeing everywhere; the per-ion distal dose ratio on/off (He 0.9687 +- 0.0603, C
1.0010 +- 0.0593, O 1.0014 +- 0.0262) are information rows, not graded. `d5a_sha256` is 7c44c02c… (attempt-2
record); the d5 archive closure holds 348 records, newest the collection run. Summary: "trigger fired: draft A-12
for H3, H4, H5". Not a clinical claim.

FIRED means only that the prospectively frozen D5 discriminator resolved; under A-11 it requires an A-12
amendment draft. It is not a model correction by itself, H5 is graded once and nothing is re-graded. Not a
clinical claim.

## B2 close-out after D5 (A-12 addendum 1)

H5 is DEFERRED by the A-11 (6) joint rule: H5 FIRED (C, He, O) and H2 is NOT_EVALUABLE for every projectile, so no one-sided Z = 1 change is made (no model, option-default or src/ionmc change). D5b resolved the expected not-yet-interacted fragment-proton reduction at 0.95 R80 of 0.125 +- 0.006 (He 220), 0.051 +- 0.001 (C 400) and 0.033 +- 0.002 (O 400 MeV/u) at N = 500 per arm; the total Z = 1 fluence ratio and the distal dose ratio on/off are consistent with 1 within 1 SE (information rows, not graded). Not covered: fragment protons above 250 MeV (the C and O values are lower bounds of the omitted attenuation), deuterons and tritons, and any comparison with data or TOPAS. FIRED is the frozen materiality criterion at campaign-scale statistics, not a measured dose bias. Not a clinical claim.

H4-16O stays FIRED and uncorrected: the only calibration-candidate 16O data are hydrogen-target rows, while the fired nodes are carbon-target, so a 16O factor would be uncited and pattern-motivated; the 16O rows stay uncalibrated, a documented limitation. Not a clinical claim.

The A-12 (2) 16O replication nodes were computed once, as information, by the `a12-replication` subcommand into `b2/a12-replication.json` (code 3114022a, logged run 20261220T164229Z-a12-replication, baseline table d882c587 only, no seeds). Replication outcomes (under `replication_outcomes`, labelled "replication"): H3-16O NOT_EVALUABLE (the two S10 Table I nodes, 16O + C at 393 MeV/u, are stored as information but labelled "not acceptance-matched": the data are θ ≤ 5.7° and the table has no deterministic fragment angular acceptance; Z_F = 7 model 271.4 mb vs 117 mb, Z_F = 6 181.2 vs 136 mb); H4-16O FIRED on 3/3 nodes (S12 16O + C 920 MeV/u d 0.157 vs 0.068; S12 16O + H 920 MeV/u d 0.085 vs 0.085; S13 16O + H 387 MeV/u d 0.213 vs 0.085; the model σ_cc interval is above every datum). It changes no B2 outcome, calibrates nothing and motivates no magnitude. Not a clinical claim.

One request under the externally-held-data category was raised at this close-out as IR-20261220-163255-DFBCA9 (`reference_requests/interventions/IR-20261220-163255-DFBCA9`, pending): it informs the operator of the H5 deferral and asks whether access to the Dudouet energy-resolved spectra behind the hadrontherapy-data.in2p3.fr login (or supplementary material) can be provided. If declined or unanswered, H1 and H2 stay UNDETERMINED, H5 stays deferred, and this is a final limitation of V3-009. Not a clinical claim.
