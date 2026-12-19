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
