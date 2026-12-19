# V3-009 Phase B2 (plan A-8 section (g), amendment A-11)

`data/`: hand transcriptions of the held-out literature tables frozen by A-11 (F0), one JSON per source
(schema `ionmc-v3009-b2-transcription-1`): S1 Dudouet 2013 (acquisition sha256 a35073d4…), S2 Dudouet 2014
(53fb966f…), S3 Zeitlin 2007 (043f598f…), S4 Zeitlin 2011 (ec18b11e…). Each file is reader A's transcription
with a `second_read` block: reader B transcribed independently from the same acquired bytes, and every
(table, projectile, target, energy, quantity) group holds the identical multiset of (value, unc) after the recorded
quantity-name normalisation (rows: S1 242, S2 16, S3 124, S4 40). Values are copied as printed; `value_text`
keeps the printed cell where it was re-scaled. Neither reader saw any model or TOPAS value. Horst 2019 (S5) is not
held-out (same experiment as the calibration-role EXFOR O2441) and is not transcribed here. The 16O H-target rows
of S4 are reserved (A-11 R4 split) and were not transcribed. No field is named `source`.

Diagnostic records `d1.json` … `triggers.json` (schema `ionmc-v3009-b2-diag-1`) follow in later records-only
commits. Not a clinical claim.
