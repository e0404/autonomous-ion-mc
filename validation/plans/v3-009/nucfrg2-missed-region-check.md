<!-- Research note (agent-authored, 2026-12-08, read-only analysis; not a result record; not a clinical claim). Source of the A-7 justification; committed verbatim from the orchestrator scratchpad. -->

# NUCFRG2 missed-region rule (eqs 38-39): does "ΔA" mean abraded or total? Read-only check, not a clinical claim

## 1. Printed text (TP-3533, cached object b92c9921..., PDF p.8 = printed p.6, right column, rendered at 200 dpi and viewed)
"The calculation is performed for ΔA = 1 to ΔA = A_P − 1 for which the cross section associated with ΔA > A_P − 0.5 is missed. This missed region corresponds to the central collisions ..."
- The symbol is plain **ΔA** with no subscript. It is the same ΔA as the calculation range ΔA = 1..A_P − 1, and that is the binned variable of eqs (27)-(29), defined as ΔA = Δ_abr + Δ_abl (eq. 24).
- (A6)-(A8) (PDF p.16) define the geometric central case r < r_T − r_P. The main text's "central collisions" is a description, not a separate criterion.
- Transcription: nucfrg2-equations.md:206-216 matches the image. Code: ion_partition.py:476 (`da_n >= ap - 0.5`), :493-501 (`top` = bins ≥ A_P, `full` = π env[0] + top when r_T > r_P). The code matches the text.

## 2. Numbers (committed module at the worktree HEAD; scratch script .../scratchpad/v3-009/missed/check.py, python -B)
"Reading T" is the committed one: total ΔA ≥ A_P − 0.5 gives (0,0). "Reading B" is the abraded-only one: Δ_abr ≥ A_P − 0.5 gives (0,0), any remaining top region is dropped. Areas are in mb, and each is the mean of the two eq.(23) branches.

| system, MeV/u | r_P / r_T fm | geometric central | top region (total ΔA) | max Δ_abr(r) | (0,0) share T | (0,0) share B | 11C / 11B mb (T = B) |
|---|---|---|---|---|---|---|---|
| 12C+16O 250 | 3.00/3.31 | 1.3 | 714 | 9.73 (< 11.5) | 0.660 | 0.003 | 13.3 / 72.2 |
| 12C+16O 400 | 3.00/3.31 | 2.8 | 714 | 10.18 | 0.660 | 0.007 | 13.4 / 72.3 |
| 4He+16O 250 | 1.87/3.31 | 61.6 | 551 | 3.11 (< 3.5) | 0.836 | 0.34 | n/a |
| 4He+16O 400 | 1.87/3.31 | 64.2 | 550 | 3.27 | 0.837 | 0.35 | n/a |
| 16O+16O 250 | equal | 0 | 638 (dropped) | 13.0 | 0 | 0 | 6.1 / 32.8 |
| 12C+12C 250 | equal | 0 | 621 (dropped) | 9.37 | 0 | 0 | 12.6 / 68.4 |

(Geometric central fraction of the total area for C+O: 0.11-0.23 %, agreeing with the researcher's ≈0.2 %. For He+O I get 0.836, not the 73 % in the brief, probably a different denominator.)

Under reading B the rule never fires: Δ_abr = F A_P (1 − e^{−C_T/λ}) < A_P for every r. The (0,0) channel would then be only the sharp-geometry overlap.

## 3. Effect on QUAL-6
The rule acts only on cells with ΔA ≥ A_P − 0.5. The ΔA = 1 bin is the same under both readings, so 11C and 11B do not change. 12C+C has r_P = r_T, so its top region is already dropped and the rule cannot affect QUAL-6 at all. The failure has other causes. TP Table 3 (PDF p.21, 12C+C 250 MeV/u, column "NUCFRG2") prints 11C 56.19, 11B 56.33, 10B 57.46, 10C 0.37 mb.
- **Charge split at A = 11.** The Rudstam formula of eq. (30) gives 11C/(11C+11B) = 0.155. Ours: 12.6/81.1. The printed value is 0.50. At A = 10 Rudstam does reproduce the printed values (10C/10B = 0.0065 vs 0.0064 printed). So for ΔA = 1 the TP code evidently does not use Rudstam; its 50/50 split matches the Z_P/A_P charge ratio of eq. (33).
- **σ(ΔA = 1).** Ours is 81 mb, printed is 112.5 mb (−28 %). The E_x = E'_x branch gives only 18.5 mb.
- **Size of the top region.** It is 50-57 % of the geometric area for C+C and C+O. That suggests the implemented ΔA(r) is steeper than the TP code's, through E'_x of eq. (21) and the eq. (16) F^3 term of 1500. That fits poorly with the TP calling it "the central collisions", but the problem is the size of ΔA(r), not the rule's variable.

## 4. "Single nucleons, no α" (from memory, not verified here)
- FIRST at GSI (Toppi et al., PRC 93 (2016) 064601), 12C + C at 400 MeV/u: α production of the order of 1 b, compared with σ_R ≈ 0.85 b. Multi-α channels are a large part of 12C breakup.
- Emulsion work on 12C → 3α (e.g. Belaga et al. 1995) shows the same pattern.
- 4He: Horst et al. 2019 (PRC 99 014603, EXFOR O2441) report mass-changing > charge-changing, i.e. 3He/3H production.
So "single nucleons, no α" is physically poor, but it is what the TP prints.

## 5. Classification
**Faithful to the TP.** This is not a transcription error, and the text is not ambiguous about the variable. Reading B contradicts the printed symbol and is effectively inert. The large (0,0) share is a consequence of the implemented ΔA(r) curve and has nothing to do with QUAL-6's 11C deficit.

Discriminating evidence, all doable as cheap scratch work:
(a) per-(Z,A) comparison of all TP Table 3 NUCFRG2 rows for 12C+C 250 with ours, separating the Σσ(ΔA) shape from the charge split;
(b) digitise TP Fig. 1 (C–Cu, ΔA vs b, both E_x curves) and overlay delta_a_curve for C+Cu;
(c) re-split ΔA = 1 by Z_P/A_P instead of Rudstam and check the printed 56.19/56.33.

## Provenance (re-run 2026-12-08, committed probe)

- **missed_region_check** (script at code SHA e91fe683): command `env IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python -B validation/plans/v3-009/probes/missed_region_check.py --out validation/plans/v3-009/probes/out/missed_region_check.json`; deterministic (no random numbers); inputs: the committed partition module and the AME2020 mass table (cache object `ame2020-mass`); log directory `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040315Z-s8q4`; output `validation/plans/v3-009/probes/out/missed_region_check.json`, sha256 `ad807344776ee193590839e0431811607bd66930a38538f3e8332980ba121853`.

The table of section 2 was reproduced by this run (geometric central 1.3 / 2.8 / 61.6 / 64.2 mb, top region 714 / 714 / 551 / 550 / 638 / 621 mb, max Delta_abr 9.73 / 10.18 / 3.11 / 3.27 / 13.0 / 9.37, (0,0) share T 0.660 / 0.660 / 0.836 / 0.837 / 0 / 0 (the module's (0,0) channel over its total), share B 0.003 / 0.007 / 0.34 / 0.35, 11C / 11B 13.3 / 72.2, 13.4 / 72.3, 6.1 / 32.8, 12.6 / 68.4 mb; geometric fraction of the total 0.11-0.23 %; 12C+C 11C + 11B = 81.1 mb). No difference from the text. (The probe's own geometric share of the central region, `shareT` = 0.646 for C+O, uses the integrated areas rather than the module's channel cross sections; the note quotes the module's share.)
