# EXFOR .x4 format note (orchestrator-written, 2026-12-21, derived from the file's own records; the IAEA Formats Manual IAEA-NDS-0207 was unreachable, HTTP 402)

From github.com/IAEA-NDS/exfor_master README ("EXFOR entry format"), verbatim:
"Each `.x4` file contains one complete EXFOR entry, beginning with `ENTRY` and ending with `ENDENTRY`. An entry contains one or more subentries: subentry `001` normally contains entry-level bibliographic information; later subentries describe reactions, experimental conditions, COMMON data, and tabulated DATA; and `NOSUBENT`, `NOCOMMON`, or `NODATA` records mark unavailable sections. EXFOR is a fixed-field exchange format. Keywords, codes, pointers, units, and column positions carry meaning; changing whitespace or wrapping lines can change the record."

Record structure as it appears in O2170.x4 (every line is a record; columns are 1-based, each record is 66 characters of content followed by an optional identification field):
- `ENTRY            O2170   <dates>` opens the entry; `ENDENTRY` closes it.
- `SUBENT        O2170NNN   <dates>` opens subentry NNN; `ENDSUBENT  <n>` closes it. `NOSUBENT      O2170NNN` marks an empty slot.
- `BIB  <nkeys> <nlines>` … `ENDBIB <nlines>`: keyword lines, keyword in columns 1-10 (e.g. `REACTION  `), text from column 12; continuation lines have blank columns 1-11.
- `COMMON <nfields> <nlines>` … `ENDCOMMON <nlines>` (or `NOCOMMON 0 0`): values that apply to every data row of the subentry (subentry 001's COMMON applies to the whole entry: `EN` = `95.` `MEV/A`). Layout identical to DATA.
- `DATA <nfields> <nrows>` … `ENDDATA <nrows+2>` (or `NODATA`): the first line after `DATA` holds the field names, the second the units, then exactly `nrows` numeric rows. The two counts on the `DATA` record are authoritative: `nfields` fields per row, `nrows` rows.
- Fields are 11 characters wide, left-justified, starting at column 1 (field k occupies columns 11(k-1)+1 … 11k). Numeric fields may be printed as `4.`, `7.5`, `0.0119726`, `8.1077E-04` or in the EXFOR implicit-exponent form `1.234-2` (= 1.234e-2) / `1.234+3`; a blank field means "no value". Parse by fixed column slicing, never by whitespace splitting of the numeric rows (a blank field would shift the columns).
- Field names used here: `ANG` (unit `ADEG`), `E` and `E-ERR` (unit `MEV/A`, fragment kinetic energy per nucleon), `DATA` and `DATA-ERR` (units `B/SR` for DA subentries, `B/SR/MEVA` for DA/DE subentries; the printed code `B/SR/MEVA` means barn per steradian per (MeV per nucleon)).
- REACTION strings of the consumed subentries have the form `(TARGET(6-C-12,X)PRODUCT,,DA)` or `(…,,DA/DE)` with TARGET in {`6-C-12`, `1-H-1`, `8-O-0`} and PRODUCT in {`1-H-1`, `1-H-2`, `1-H-3`, `2-HE-4`}.
