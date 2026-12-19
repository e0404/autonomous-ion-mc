# NUCFRG2 equations as implemented (TP-3533) — provenance and transcription

Provenance: NASA TP-3533 (Wilson et al. 1995), cached PDF sha256 b92c992112ee72f9ad41ca3a2a89b6527bd9fc55d00ab6ad92ba61af95d99e49,
acquisition 9872a9c34ea54e14a7c45616260e46c3. Transcribed from page images by one agent and independently re-read by a
second agent, 54/54 equations agree (2026-11-30).

Implemented deviations and engineering choices (module `src/ionmc/nuclear/ion_partition.py`, docstring):
- (A9): the printed denominator mu^(1/2) is a misprint; mu^3 implemented (continuity with (A12), proven analytically in section 3 below).
- (A4): beta = r/(r_P + r_T).
- ENG: radii r_j = 1.29 sqrt(r_rms^2 - 0.84^2); hydrogen target r_T = 1.29 r_rms; r_P = r_T on the r_P > r_T branch;
  non-relativistic c.m. energy; E_tot(r) = E_i - 5 Delta A(r) exact per r; r-grid and annulus-to-bin assignment;
  branch-wise E_x (eq.23: cross sections of the E_x = E'_x and E_x = 0 branches averaged, S2b fix 1); Rudstam normalisation over the feasible Z_F; unbound fractions (A = 5, 8, 9) applied after the split and
  the eq.(31) rules, AME-unbound nuclides decayed, AME-bound removed share dropped; partition ordering; up to four candidates per channel (the two eq.(23) branches, each with its own
  channel-mean abraded nucleon number, floor/ceil with linear weights, mixture weights sigma_b/(sigma_1 + sigma_0)).

# Part 1: transcription (nucfrg2-transcription.md, verbatim)

# NUCFRG2 (NASA TP-3533, Wilson et al. 1995) — transcription of abrasion–ablation equations

Source: cached PDF sha256-name b92c992112ee72f9ad41ca3a2a89b6527bd9fc55d00ab6ad92ba61af95d99e49 (50 PDF pages).
Method: pages rendered with mutool at 150 dpi (whole pages) and 300 dpi (crops of eqs 18, 21, 23, 30, A1, A2, A9–A13); every
equation below was read from the IMAGE. The OCR text layer was used only for cross-checking; it drops Greek letters
(Δ, σ, λ, ρ, π, α, ν, μ, β) and garbles fractions/exponents but, apart from those losses, shows no substantive
disagreement with the images (cross-check notes are given where relevant).
Page map: printed p.3 = PDF p.5; p.4 = PDF 6; p.5 = PDF 7; p.6 = PDF 8; p.9 = PDF 11; p.10 = PDF 12; p.14 = PDF 16; p.15 = PDF 17.
Notation: sqrt() = square root; ^ = power; _ = subscript; "≈" as printed.
Nothing in eqs (1)–(39), (59)–(60), (A1)–(A13) was ILLEGIBLE at 150/300 dpi.

Context sentences (printed p.2, PDF p.4, bottom; and p.3 top), NUCFRG2 changes relative to earlier versions, verbatim gist:
"A coulomb trajectory correction that includes the effects of an energy downshift has been added (ref. 29). The
transmission factor is evaluated at the maximum overlap in the interaction zone. The spectator nucleons in the
interaction zone are now assumed to be poorly bound to the spectators of the abraded fragment outside the interaction
zone and undergo preequilibrium emission. A unitarity correction is made for targets with A > 63. Finally, a correction
to the semiempirical excess surface distortion energy is made for light projectiles."
Earlier improvements (p.2): energy-dependent nuclear mean free path (ref. 27, based on Dymarz and Kohmura ref. 28), nuclear
radii extracted from experimental charge distributions (ref. 27), coulomb dissociation (ref. 26).

---------------------------------------------------------------------------------------------------------
## Section "Semiempirical Fragmentation Model" (printed p.3, PDF p.5)

(1)  E_tot = (1/2) μ rdot^2 + ℓ^2 / (2 μ r^2) + Z_P Z_T e^2 / r
     E_tot = total energy in the center of mass; r = relative distance between the charge centers; rdot = its time
     derivative; μ = reduced mass; ℓ = angular momentum; Z_P, Z_T = atomic numbers of projectile and target nucleus;
     e = electric charge, "(That is, e^2 = 2 R_y a_o, where R_y is the Rydberg constant and a_o is the Bohr radius.)"
     [Note: μ here is the reduced mass; the appendix reuses μ for r_T/r_P — different quantity.]

(2)  ℓ^2 = 2 μ E_tot b^2
     (b = impact parameter.)

(3)  E_tot = E_tot b^2 / r^2 + Z_P Z_T e^2 / r          ("distance of closest approach is given by equation (1) for rdot = 0")

(4)  b^2 = r (r − r_m)

(5)  r_m = Z_P Z_T e^2 / E_tot
     "Note that r_m is the distance of closest approach for zero impact parameter."
     Text: "At a given impact parameter, there is a distance of closest approach r for which the interaction takes place.
     When r is large, the interaction is dominated by coulomb excitation ... (ref. 30)."

## "Abrasion Process Description" (printed p.3, PDF p.5)

(6)  ∫ V(R + z) dz ≈ σ ρ_P C_P(R) ρ_T C_T(R)
     R = position vector in the impact plane (bold); z = longitudinal position component (bold); σ = two-body cross
     section that includes Pauli blocking; ρ_P, ρ_T = projectile and target mass density; C_P(R), C_T(R) = projectile and
     target chord at position R along z (ref. 31). Text: "The amount of nuclear material removed from the projectile in the
     collision at a given impact separation is the volume of the overlap region times an attenuation factor that is
     evaluated at the maximum product of the chords in equation (6)."

(7)  Δ_abr = F A_P [1 − exp(−C_T / λ)]
     "number of participating projectile constituents in the interaction zone"; A_P = projectile mass number;
     λ = mean free path; C_T = "the value of C_T(R) that maximizes equation (6)"; F = fraction of the projectile in the
     interaction zone, given in the appendix (refs. 5, 6, 32, 33).

Case r_T > r_P ("is given for r_T > r_P as"):
(8)  C_T = { 2 sqrt(r_T^2 − x^2)    if x > 0
           { 2 sqrt(r_T^2 − r^2)    if x ≤ 0
(9)  x = (r_P^2 + r^2 − r_T^2) / (2r)
     r_P, r_T = projectile and target radius, "related to the root-mean-square charge radius (r_rms) of electron
     scattering":  r_j ≈ 1.29 sqrt(r_rms^2 − 0.84^2)   (ref. 31). [Units not printed; fm implied.]

Case r_P > r_T ("When r_P > r_T, the chord C_T is given as"):
(10) C_T = { 2 sqrt(r_T^2 − x^2)    if x > 0
           { 2 r_T                  if x ≤ 0
(11) x = (r_T^2 + r^2 − r_P^2) / (2r)            [NOTE: x in (11) differs from x in (9): r_P and r_T swapped.]
     The case r_P = r_T is not explicitly assigned to either branch in the text.

Text (p.4 top): "(The b in ref. 5 is replaced by the r in the equations presented herein.)"
[Implementation-relevant: the appendix (A4) is printed with b, see below.]

(12) Δ_spc = A_P F exp(−C_T / λ)                  (printed p.4, PDF p.6)
     "number of projectile spectator constituents in the interaction zone". "The spectator constituents are assumed to be
     only loosely bound to the projectile constituents outside the interaction zone."

(13) λ = 16.6 / E^0.26
     "The nuclear mean free path is taken as"; E = projectile energy in MeV/nucleon (refs. 27 and 28). Units of λ are not
     printed (fm implied by its use in exp(−C_T/λ)).
     Text: "The charge ratio of the removed nucleons is assumed to be that of the initial projectile nucleus, an assumption
     that ignores polarization effects."

## "Surface Distortion and Collisional Excitation" (printed p.4, PDF p.6)

(14) ΔS = 4 π r_P^2 [1 + P − (1 − F)^(2/3)]
     "excess surface area"; F and P defined in the appendix (ref. 32).

(15) E'_S = 0.95 ΔS
     "For small surface distortions ΔS in units of fm^2, the excitation energy E'_S in units of MeV".
     Text: "At the impact separations r << r_P + r_T, the projectile spectator group is left far from equilibrium and the
     0.95 MeV/fm^2 coefficient requires correction that is taken herein as a semiempirical parameter f given by"

(16) f = 1 + 5F + [1500 − 320 (A_P − 12)] F^3
     "where the quantity in the square brackets is limited to values between 0 and 1500. The cubic coefficient F^3
     provides a correction for light projectiles that are unstable because of large surface distortions."
     (i.e. bracket = clamp(1500 − 320(A_P − 12), 0, 1500); exponent on F is 3.)

(17) E_S = E'_S f
     "The semiempirical surface excitation energy". Text (p.4 right column, top): "Note that the correction factor
     approaches 1 as Δ_abr becomes small."

UNBOUND-FRAGMENT RULE (p.4 right column, verbatim): "As before, we assume that fragments with a mass number of 5 are
unbound, 90 percent of fragments with a mass number of 8 are unbound, and 50 percent of fragments with a mass number of
9 are unbound." (The report does not state how the unbound share is redistributed.)

Second excitation source, text (p.4): "The rate of energy loss of a nucleon when passing through nuclear matter is taken
as 13 MeV/fm (ref. 34). The energy deposit is assumed to be symmetrically dispersed about the azimuth so that at the
interface 6.5 MeV/fm per nucleon is the average rate of energy transferred into excitation energy. This energy is
transferred in single particle collisions. In half the events, the energy is transferred to excitation energy of the
projectile and in the remaining events, the projectile excitation energy remains unchanged. ... length of the longest
chord C_ℓ in the projectile surface interface. This chord length is the maximum distance traveled by any target
constituent through the projectile interior and is given by"

(18) C_ℓ = { 2 (r_P^2 + 2 r r_T − r^2 − r_T^2)^(1/2)    (r > r_T)
           { 2 r_P                                    (r ≤ r_T)

(19) C_t = 2 (r_P^2 − b_P^2)^(1/2)
     C_t = "maximum chord transverse to the projectile velocity that spans the projectile surface interface".
(20) b_P = (r_P^2 + r^2 − r_T^2) / (2r)

(21) E'_x = 13 C_ℓ + (1/3) 13 C_ℓ (C_t − 1.5)
     "where the second term contributes only if C_t > 1.5 fm. The effective longitudinal chord length for these remaining
     nucleons is assumed to be one third the maximum chord length." "total excitation energy transferred across the
     participant and spectator interface". [Coefficient printed is 13 (not 6.5) in both terms; units: 13 MeV/fm × fm → MeV.]

## "Nuclear Ablation" (printed p.4–5, PDF p.6–7)

ONE-NUCLEON-PER-10-MeV RULE: "a nucleon is assumed to be removed for every 10 MeV of excitation energy and is determined by"
(22) Δ_abl = (E_s + E_x) / 10 + Δ_spc
     [Image prints lowercase subscript "E_s" here; eq (17) defines E_S (uppercase). OCR also "Es". Presumably E_S of (17).]
     "where Δ_spc are the loosely bound projectile spectators in the interaction zone that are emitted prior to the
     equilibrium deexcitation process (ref. 4)."
     Δ_abl is not explicitly rounded/integerised in the text.

DOUBLE-VALUED EXCITATION: "the E_x is double valued as"
(23) E_x = { E'_x    (P_x = 1/2)
           { 0       (P_xbar = 1/2)          [second subscript is x with an overbar]
     "where P_j is the corresponding probability of occurrence for each value of E_x in the collision."

## "Nuclear Abrasion-Ablation Model" (printed p.5, PDF p.7)

(24) ΔA = Δ_abr(b) + Δ_abl(b)
     "The impact parameter is related to the impact separation r by equation (4) for a coulomb trajectory."

(25) E_f = E_i − 10 ΔA
     "which assumes that 10 MeV is the average binding energy" (MeV).
(26) E_tot = (1/2)(E_i + E_f) = E_i − (1/2)(10 ΔA)
     "The kinetic energy used in the closest approach calculation is the average of the initial and the final energies."
     Text: "A real collision would be given by a statistical distribution between the limits shown by these two curves
     [Fig. 1: E_x = E'_x and E_x = 0]. The average event will be calculated as if the two extremes occurred with equal
     probability as noted in equation (23)." (Fig. 1: C–Cu, ΔA vs b, high energies.)

(27) σ(ΔA) = π b_2^2 − π b_1^2
     (Bowman, Swiatecki, Tsang, ref. 4) "where b_2 is the impact parameter for which the volume of intersection of the
     projectile contains Δ_abr nucleons and the resulting excitation energies release Δ_abl additional nucleons at the
     rate of 1 nucleon for every 10 MeV of excitation so that"
(28) Δ_abr(b_2) + Δ_abl(b_2) = ΔA − 1/2
(29) Δ_abr(b_1) + Δ_abl(b_1) = ΔA + 1/2        ("and similarly for b_1")

RUDSTAM CHARGE DISPERSION:
(30) σ(A_F, Z_F) = F_1 exp[ −R |Z_F − S A_F + T A_F^2|^(3/2) ] σ(ΔA)
     (absolute value |…| raised to 3/2, confirmed at 300 dpi) "where the values of R = 11.8 / A_F^D, D = 0.45,
     S = 0.486, and T = 3.8 × 10^−4 are taken from Rudstam and F_1 is a normalizing factor so that"
(31) Σ_{Z_F} σ(A_F, Z_F) = σ(ΔA)
     [A_F = fragment mass number; F_1 is NOT the abrasion fraction F.]
     Text (p.6 top, PDF p.8): "The formula of Rudstam for σ(ΔA) was not used because his ΔA dependence is too simple and is
     not useful for heavy targets. For fragments with a mass of 9, the cross sections were reduced by a factor of 2.6, and
     for fragments with a mass of 7, cross sections were increased by a factor of 1.25 and distributed between 7Li and 7Be
     with factors of 0.52 and 0.48, respectively."
     [Not stated: ordering/compounding of the A=9 factor-2.6 reduction with the 50%-unbound rule for A=9; whether the
     0.52/0.48 split replaces the Rudstam Z-distribution for A=7 (wording suggests it does).]

## Charge/mass bookkeeping (printed p.6, PDF p.8)

(32) ΔZ = Z_P − Z_F        (Z_F fragment charge, Z_P projectile charge; "charge conservation")
(33) Z_abr = Z_P Δ_abr / A_P
     "the abraded nucleon charge is assumed to be proportional to the charge fraction of the projectile nucleus"
     (ignores giant-dipole charge separation of Morrissey et al., ref. 33).
(34) Z_abl = ΔZ − Z_abr
     "Similarly, mass is conserved to obtain A_abl." (no separate numbered equation; by analogy A_abl = ΔA − Δ_abr — the
     explicit formula is NOT printed.)

HELIUM-MAXIMISING PARTITION: "the helium production is maximized in the ablation process as"
(35) N_α = [Int(Z_abl/2), Int(A_abl/4)]_minimum        (Int(x) = integer part of x)
     "The other light isotopes are likewise maximized from the remaining ablated mass and charge numbers in the order of
     decreasing binding energy." [The report does NOT list the isotopes or their order explicitly; it only says (below)
     "the term i ranges over the mass numbers 2, 3, and 4 for ablated particles".]
(36) N_p = Z_abl − Σ_i Z_i N_i                  ("number of protons produced is given by charge conservation")
(37) N_n = A_abl − N_p − Σ_i A_i N_i            ("mass conservation"; i over mass numbers 2, 3, 4)

Range/missed regions (p.6 right column): "The calculation is performed for ΔA = 1 to ΔA = A_P − 1 for which the cross
section associated with ΔA > A_P − 0.5 is missed. This missed region corresponds to the central collisions for which it
is assumed that the projectile disintegrates into single nucleons if r_P < r_T then"
(38) N_p = Z_P
(39) N_n = A_P − Z_P
     "Otherwise, this missed region is ignored. The energetic target fragments are being ignored as well as the mesonic
     components. The peripheral collisions with ΔA < 0.5 are also missing. The most important process in these
     collisions with large impact separations will be the coulomb dissociation process (ref. 30)."
     (Eqs (40)–(43) on p.6 are electromagnetic dissociation; out of scope, not transcribed.)

HYDROGEN TARGET: no hydrogen-target special case is stated anywhere in eqs (1)–(39) or the appendix. Hydrogen appears only
in reference titles; a polyethylene (CH2)x comparison (Fig. 7, p.10) gives no special formula.

## Unitarity correction (outside 1–39, included for completeness; printed p.9–10, PDF p.11–12)
p.9: "In generating nuclear data for transport studies, a correction is applied to targets with a charge number greater
than 29 to ensure mass conservation." [p.2 says "targets with A > 63" — both statements as printed.]
(59) A_P σ_abs = Σ A_i σ_i          (p.9; "lack of unitarity given by the condition"; sum index i unlabeled)
(60) N_R = A_p σ_abs / Σ_j A_j σ_j  (p.10; "renormalization factor N_R to individual fragment cross sections ... where p
     denotes the projectile and j the fragment. This unitarity factor is used in the final database but is not included
     in tables 1 to 7.")  σ_abs formula itself is not in eqs 1–39 (not transcribed).

---------------------------------------------------------------------------------------------------------
## Appendix "Abrasion Model Formula" (printed p.14–15, PDF p.16–17)

"Two functions F and P used in the formalism given in the text ... For r_T > r_P, where r_T is target radius and r_P is
projectile radius, we have"

(A1) P = 0.125 (μν)^(1/2) (1/μ − 2) ((1 − β)/ν)^2 − 0.125 [0.5 (μν)^(1/2) (1/μ − 2) + 1] ((1 − β)/ν)^3
(A2) F = 0.75 (1 − ν)^(1/2) ((1 − β)/ν)^2 − 0.125 [3 (1 − ν)^(1/2) − 1] ((1 − β)/ν)^3
with
(A3) ν = r_P / (r_P + r_T)
(A4) β = b / (r_P + r_T)          [printed with b; main text p.4 says "The b in ref. 5 is replaced by the r in the
                                   equations presented herein" -> β = r/(r_P + r_T) in NUCFRG2 usage]
(A5) μ = (1/ν) − 1 = r_T / r_P
"(See ref. 32.) Equations (A1) and (A2) are valid when the collision is peripheral (i.e., the two nuclear volumes do not
completely overlap). In this case, the impact separation r is restricted so that"
(A6) r_T − r_P ≤ r ≤ r_T + r_P
"If the collision is central, then the projectile nucleus volume completely overlaps the target nucleus volume
(r < r_T − r_P), and all the projectile nucleons are abraded. In this case, equations (A1) and (A2) are replaced by"
(A7) P = −1
(A8) F = 1
"and there is no ablation of the projectile, because it was destroyed by the abrasion."

"For the case where r_P > r_T and the collision is peripheral, equations (A1) and (A2) become"
(A9)  P = 0.125 (μν)^(1/2) (1/μ − 2) ((1 − β)/ν)^2
          − 0.125 { 0.5 (ν/μ)^(1/2) (1/μ − 2) − [ (1/ν)(1 − μ^2)^(1/2) − 1 ] [(2 − μ) μ]^(1/2) / μ^(1/2) } ((1 − β)/ν)^3
      (denominator printed as μ^(1/2), verified at 300 dpi — see consistency finding below)
(A10) F = 0.75 (1 − ν)^(1/2) ((1 − β)/ν)^2
          − 0.125 { 3 (1 − ν)^(1/2) / μ − [1 − (1 − μ^2)^(3/2)] [1 − (1 − μ)^2]^(1/2) / μ^3 } ((1 − β)/ν)^3
"where the impact separation is restricted so that"
(A11) r_P − r_T ≤ r ≤ r_P + r_T
"(See ref. 33.) For a central collision (r < r_P − r_T) with r_P > r_T, equations (A9) and (A10) become"
(A12) P = [ (1/ν)(1 − μ^2)^(1/2) − 1 ] [ 1 − (β/ν)^2 ]^(1/2)
(A13) F = [ 1 − (1 − μ^2)^(3/2) ] [ 1 − (β/ν)^2 ]^(1/2)
(In the r_P > r_T case μ = r_T/r_P < 1.) Not stated: r ≥ r_P + r_T (no overlap) — implicitly no abrasion; r_P = r_T case.

### Consistency finding (my check, not part of the report; for the verifier)
Numerically evaluating the transcribed formulas (Python, β = r/(r_P+r_T)):
- r_T > r_P (r_P=3, r_T=5): at r = r_T − r_P, (A1)/(A2) give P = −1, F = 1, exactly matching (A7)/(A8); at r = r_P + r_T,
  P = F = 0. Consistent.
- r_P > r_T (r_P=5, r_T=3): at r = r_P − r_T, (A10) F = 0.447259 equals (A13) F = 0.447259 (continuous). But (A9) as
  printed gives P = 0.07156 while (A12) gives P = 0.25662. Replacing the printed denominator μ^(1/2) in (A9) by μ^3
  (analogous to (A10)) gives P = 0.25662, i.e. exactly continuous with (A12) (analytically: the boundary value becomes
  μ^3·H·(2−μ)^(1/2) with μ^3 instead of H·[(2−μ)μ]^(1/2)). This strongly suggests a typesetting error in (A9) of TP-3533
  (likely μ^3 in the original Gosset et al. / ref. 33 expression). Recommend checking against ref. 32/33 (Gosset et al.
  1977 PRC 16, 629 or the NUCFRG/HZEFRG1 source) before implementing; the printed form is transcribed above unchanged.

OCR cross-check: no image/OCR disagreement found beyond OCR loss of Greek glyphs/fraction layout (e.g. OCR "= 16:6=E0:26"
for λ = 16.6/E^0.26; OCR "Es" in (22) agrees with the image's lowercase s).

Not a clinical claim.

# Part 2: independent second reading, sections 2 and 3 (nucfrg2-check.md, verbatim)

## 2. Discrepancy table (first transcription vs my reading)

| Eq | First transcription | My reading | Verdict |
|---|---|---|---|
| (1) | 1/2 mu rdot^2 + l^2/(2 mu r^2) + Z_P Z_T e^2/r | same | AGREE |
| (2) | l^2 = 2 mu E_tot b^2 | same | AGREE |
| (3) | E_tot = E_tot b^2/r^2 + Z_P Z_T e^2/r | same | AGREE |
| (4) | b^2 = r(r - r_m) | same | AGREE |
| (5) | r_m = Z_P Z_T e^2/E_tot | same | AGREE |
| (6) | ~= sigma rho_P C_P(R) rho_T C_T(R) | same | AGREE |
| (7) | F A_P[1 - exp(-C_T/lambda)] | same | AGREE |
| (8) | 2sqrt(r_T^2-x^2) x>0; 2sqrt(r_T^2-r^2) x<=0 | same | AGREE |
| (9) | (r_P^2+r^2-r_T^2)/(2r); 1.29 sqrt(r_rms^2-0.84^2) | same | AGREE |
| (10) | 2sqrt(r_T^2-x^2) x>0; 2 r_T x<=0 | same | AGREE |
| (11) | (r_T^2+r^2-r_P^2)/(2r) | same | AGREE |
| (12) | A_P F exp(-C_T/lambda) | same | AGREE |
| (13) | 16.6/E^0.26, MeV/nucleon | same | AGREE |
| (14) | 4 pi r_P^2[1+P-(1-F)^(2/3)] | same | AGREE |
| (15) | 0.95 Delta_S (fm^2 -> MeV) | same | AGREE |
| (16) | 1+5F+[1500-320(A_P-12)]F^3, clamp [0,1500] | same (300 dpi) | AGREE |
| (17) | E_S = E'_S f | same | AGREE |
| (18) | 2(r_P^2+2 r r_T-r^2-r_T^2)^(1/2) (r>r_T); 2 r_P (r<=r_T) | same (300 dpi); equals 2 sqrt(r_P^2-(r-r_T)^2) | AGREE |
| (19) | 2(r_P^2-b_P^2)^(1/2) | same | AGREE |
| (20) | (r_P^2+r^2-r_T^2)/(2r) | same | AGREE |
| (21) | 13 C_l + (1/3)13 C_l (C_t-1.5), 2nd term only if C_t>1.5 fm | same (300 dpi) | AGREE |
| (22) | (E_s+E_x)/10 + Delta_spc, lowercase s | same | AGREE |
| (23) | E'_x (P_x=1/2); 0 (P_xbar=1/2) | same (300 dpi) | AGREE |
| (24) | Delta_abr(b)+Delta_abl(b) | same | AGREE |
| (25) | E_i - 10 Delta A | same | AGREE |
| (26) | 1/2(E_i+E_f) = E_i - 1/2(10 Delta A) | same | AGREE |
| (27) | pi b_2^2 - pi b_1^2 | same | AGREE |
| (28) | = Delta A - 1/2 | same | AGREE |
| (29) | = Delta A + 1/2 | same | AGREE |
| (30) | F_1 exp[-R|Z_F - S A_F + T A_F^2|^(3/2)] sigma(Delta A); R=11.8/A_F^0.45, S=0.486, T=3.8e-4 | same (300 dpi) | AGREE |
| (31) | Sum_{Z_F} = sigma(Delta A); A=9 /2.6; A=7 x1.25, 0.52/0.48 | same | AGREE |
| (32) | Z_P - Z_F | same | AGREE |
| (33) | Z_P Delta_abr/A_P | same | AGREE |
| (34) | Delta Z - Z_abr; A_abl formula not printed | same | AGREE |
| (35) | min[Int(Z_abl/2), Int(A_abl/4)] | same | AGREE |
| (36) | Z_abl - Sum Z_i N_i | same | AGREE |
| (37) | A_abl - N_p - Sum A_i N_i, i = 2,3,4 | same | AGREE |
| (38) | N_p = Z_P (if r_P < r_T) | same | AGREE |
| (39) | N_n = A_P - Z_P | same | AGREE |
| (59) | A_P sigma_abs = Sum A_i sigma_i | same | AGREE |
| (60) | A_p sigma_abs / Sum_j A_j sigma_j; not in tables 1-7 | same | AGREE |
| (A1) | as above | same | AGREE |
| (A2) | as above | same | AGREE |
| (A3) | r_P/(r_P+r_T) | same | AGREE |
| (A4) | b/(r_P+r_T), printed b; text says use r | printed b; p.4 text "b in ref. 5 is replaced by the r" | AGREE (see note) |
| (A5) | 1/nu - 1 = r_T/r_P | same | AGREE |
| (A6) | r_T - r_P <= r <= r_T + r_P | same | AGREE |
| (A7) | P = -1 | same | AGREE |
| (A8) | F = 1 | same | AGREE |
| (A9) | denominator printed mu^(1/2) | printed mu^(1/2) (300 dpi, unambiguous) | AGREE (on what is printed; printed form is a misprint, see below) |
| (A10) | ... /mu^3 | same | AGREE |
| (A11) | r_P - r_T <= r <= r_P + r_T | same | AGREE |
| (A12) | [(1/nu)(1-mu^2)^(1/2) - 1][1-(beta/nu)^2]^(1/2) | same | AGREE |
| (A13) | [1-(1-mu^2)^(3/2)][1-(beta/nu)^2]^(1/2) | same | AGREE |

Totals: 54 rows; AGREE 54, DISAGREE 0, UNRESOLVED 0.
Non-equation nit: the first file attributes "unitarity correction for targets with A > 63" to p.2; on the page image it is
printed p.3 (PDF 5), left column top (paragraph continuing from p.2). Content correct.

## 3. Focus items

(A9) - VERDICT: printed denominator is mu^(1/2) (exactly as both transcriptions read). It is a MISPRINT; the correct
denominator is mu^3. Evidence is analytic and independent of refs 32/33:
 at the peripheral/central boundary r = r_P - r_T one has beta = 2nu - 1, (1-beta)/nu = 2mu, so the cubic factor is 8mu^3.
 The 0.125(mu nu)^(1/2)(1/mu-2)(2mu)^2 term and the 0.125*0.5(nu/mu)^(1/2)(1/mu-2)(2mu)^3 term cancel exactly, leaving
 P_boundary = mu^3 [(1/nu)(1-mu^2)^(1/2) - 1] [(2-mu)mu]^(1/2) / DEN, while (A12) at the same point gives
 [(1/nu)(1-mu^2)^(1/2) - 1][1-(1-mu)^2]^(1/2) = [...][(2-mu)mu]^(1/2) (beta/nu = 1 - mu). Continuity <=> DEN = mu^3.
 The identical mechanism makes (A10) (printed mu^3) continuous with (A13), and (A1)/(A2) reduce exactly to (A7)/(A8)
 at r = r_T - r_P. Numerical check (my script .../scratchpad/v3-009/a9cont.py):
   r_P=3, r_T=2: A12 = 0.228405; A9 with mu^(1/2) = 0.082885, mu^3/2 = 0.124328, mu^3 = 0.228405; A10 = A13 = 0.552404.
   r_P=4.6, r_T=2.7: A12 = 0.259397; A9(mu^3) = 0.259397; A9(mu^(1/2)) = 0.068467.
   r_P=3, r_T=1.2: A12 = 0.226497; A9(mu^3) = 0.226497; A9(mu^(1/2)) = 0.022920.
 Both A9(mu^3) and A10 vanish at r = r_P + r_T. This agrees with the first agent's finding (their r_P=5, r_T=3 case).
 Gosset et al. PRC 16 (1977) 629 / Morrissey et al. (ref. 33): an open copy could not be retrieved in budget ->
 primary-source check UNVERIFIABLE; the mu^3 correction is established by the continuity derivation (strong, not by
 citation). Recommend: implement mu^3 and add a unit test asserting P continuity at r = r_P - r_T (and F, and A1/A7).

(A4) - printed beta = b/(r_P + r_T). The p.4 sentence "(The b in ref. 5 is replaced by the r in the equations presented
 herein.)" directs use of the impact separation r (Coulomb-corrected via eq. 4) in the appendix functions; all appendix
 range conditions (A6), (A11) are also written in r. Recommendation: beta = r/(r_P + r_T), b->r mapping via eq. (4)
 with E_tot from (26). Engineering choice, declare it.

(18), (21), (23), (30): read at 300 dpi; no transcription discrepancy. Interpretation flags (not transcription errors):
 (21) uses 13 MeV/fm in both terms although the text mentions 6.5 MeV/fm per nucleon at the interface - the 50/50 rule
 of (23) is where the halving enters (average = 6.5 C_l...), so the printed 13 is consistent with the text; implement
 as printed. (30): absolute value raised to 3/2, A_F^2 inside; R depends on A_F (not Delta A).

Other printed anomalies noticed: Fig. 5 (p.9) y-axis has "250" printed twice (tick-label misprint; irrelevant to eqs).
Table 3 footnote b ("From reference 36", Bertulani & Baur, Phys. Rep. 1988) is evidently a citation misnumber: the
12C 250 MeV/u isotope data are Kidd et al. PRC 37 (1988) 2613 = ref. 38 (cited in text p.9). Tables 4/5 footnote
"references 37 and 39" (37 = Aleixo & Bertulani, Coulomb excitation) likely also misnumbered.


QUAL-6 outcome: see README section 5 and amendment A-2.

Not a clinical claim.
