# NUCFRG2 implementation: engineering notes recorded after the blind D3(a) audit (companion of `nucfrg2-equations.md`)

`nucfrg2-equations.md` is the audited, byte-pinned transcription (its sha256 is bound in `b2/data/d3a-audit.json` and
`b2/d3a.json`); it is not edited after the audit. Engineering choices found by the audit are recorded here and in
decision 0047 (A-12 section); the module docstring of `src/ionmc/nuclear/ion_partition.py` carries the same text with
the next `src/ionmc` commit. Not a clinical claim.

- ENG (2026-12-19, plan A-12 item (1); confirmed discrepancy of the blind audit, no code change): eq. (15) is implemented
  as E_S = 0.95 * max(Delta S, 0) * f (`ion_partition.py`, line 258 at c53e1fff), where the paper prints
  E'_S = 0.95 Delta S and E_S = E'_S f with no sign restriction. Reason: an excitation energy is non-negative; the paper
  calls eq. (15) a small-distortion formula; Delta S < 0 occurs only at F >~ 0.95 next to the (A7)/(A8) central limit
  where Delta S = 0. Without the clamp E_S would reach about -2.7 GeV (12C + C) and near-central collisions would be
  booked as Delta A < 0.5 (model-only scratchpad probe of the A-12 planner, no data). The clamp is inactive for every H
  target and for 16O + C; its effect on the shipped tables is measured by the A-12 regression tests (plan A-12 clarification 2): sigma_cc
  moves by at most 0.0429 % (4He + C, 1000 MeV/u; bound 0.1 % holds); a Delta Z share moves by up to 0.005727
  (16O + Ca, 1000 MeV/u), which MISSES the 0.002 that A-12 (1) had stated (every grid node evaluated; recorded,
  test kept as strict xfail; A-12 clarification 4).
- ENG note (same date; unconfirmed by the audit, documented): eq. (19) C_t is set to 0 in the central region with
  r_P > r_T (`ion_partition.py`, line 265 at c53e1fff), where the paper's square root has a negative argument and C_t
  is undefined; no cited alternative exists (the geometric reading C_t = 2 r_T is uncited and is not adopted).
