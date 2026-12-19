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
