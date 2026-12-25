# A-15 condition (i) source search: cited or calibration-role form for the H1-12C (D1, α/p) correction

Status: COMPLETE (2026-12-22). Revision 2026-12-22 (review T4/T5): Expected-D1-effect paragraphs marked
information only and stripped of data comparisons; local paths removed (sources cited by URL and fetch date); rows
C11-C14 added; sections (a)/(b) updated. Revision 2026-12-22 (Codex REVIEW-c8bf88eb): row C15
(PourArsalan-Townsend 2013) and classification table C16 (other named models) added; sections (a)/(b) updated. Revision
2026-12-22 (Codex REVIEW-a2a5ae41): C15 re-examined with the 2012 PourArsalan dissertation (constants, anchors,
domain, NUCFRG3 integration) and NTRS 20200002751; verdict unchanged (R2), missing elements named; (a)/(b) updated. Revision 2026-12-22 (Codex
REVIEW-5f117520): C1 settled on public sources (NTRS 20200005597, citation contexts, PourArsalan 2012 ch. 2-3,
RAADFRG record): not admissible on the public record (magnitude not fixed by an accessible cited source), R3 satisfied,
reference-request paragraph added; (a)/(b) updated. Revision 2026-12-22 (independent-reviewer
R2 ruling on Codex REVIEW-5f117520, Branch I): C1 INADMISSIBLE on the public record on the transfer ground (magnitude
not relied on; residual stated; reference request non-blocking); energy domain demoted to a caveat where the source
gives a definite value; C1b, C2, C4, C5, C6 (wording), C11-C16 re-grounded; central-channel wording removed as a ground; (a)/(b)
rewritten. Read-only research memo; no project file changed; no transport,
no model evaluation, no EXFOR O2170/O2218 value used. UNVERIFIED = not checked against a fetched primary source.
Not a clinical claim.

## 0. Rule texts applied (plan = validation/plans/v3-009-acceptance.md, worktree 1eb4073)
- A-8 (g) rule (1) (plan l.1389-1390): "A correction is admissible only where its trigger fired, with form and
  magnitude fixed by a cited source or by `calibration`-role data."
- A-14 (4) FIRED-row reading (plan l.1663-1677): form and magnitude "from a cited source or `calibration`-role data
  (rule R2; never from E1, never from a B2 excess, R3)"; condition (i): record "sources, dates, and the R2/R3 reason
  each candidate is inadmissible". If an admissible form is identified it must be adopted before fresh-case transport
  or deferred with a non-schedule reason.
- Operational readings of R2/R3 as used in A-12 (plan l.1139 (0)(b), l.1143, l.1195): R2 = the form must be
  source-authorised (an uncited or engineering form is rejected under R2; no tuning to evaluation data);
  R3 = no pattern-motivated form and no form/magnitude fitted to the data that fired the hypothesis (E1 = O2170, S1)
  or to reserved data. R4 (plan l.840-841, l.1139): roles are per ACQUISITION/experiment; a calibration acquisition
  never grades; an evaluation acquisition consumed once a model value exists never calibrates.
- Data roles (plan l.849-866; A-14 (2), (8) l.1470-1815; 0047 §3 l.140-160):
  calibration = Toshito 2007 Table III, EXFOR O1044 (Golovchenko 2002), O2435, O2441 (Horst; S5 is the same
  experiment); evaluation = S1 Dudouet 2013 (= E1 / O2170), S2 Dudouet 2014 (O2218 header only), S3 Zeitlin 2007,
  S4 Zeitlin 2011 C-target rows, S10-S14 (A-12); reserved = O2170 class (c) subentries, all O2218 except 001, S4
  16O H-target rows; not acquired = S6 Haettner 2013, S7 Rovituso 2017, S9 Toppi 2016. None of the calibration sets
  carries α/p or light-fragment information (0047 l.150-160).
- Construction exclusion: Geant4 QMD/BIC/INCL excluded as construction (0047 l.137-138); decision 0048 §2.7
  (decisions/0048-fragmentation-event-library.md l.293-296): the exclusion "stays in force for the default table and
  for arm A"; superseded only for an explicitly selected, lineage-labelled library arm.

## 1. Candidate table

Fetch date for every URL below: 2026-12-22. Downloaded documents were read as extracted text only; they are
identified here by URL, fetch date and (where recorded) sha256 of the fetched bytes. "Expected D1 effect" paragraphs
are INFORMATION ONLY: qualitative statements about the direction in which the MODEL's α/p would move, derived from
the form alone; they select no candidate, set no magnitude and are not a comparison with any data value.

### C1. NUCFRG3 (Adamczyk et al. 2012)
- Citation: A.M. Adamczyk, R.B. Norman, S.I. Sriprisan, L.W. Townsend, J.W. Norbury, S.R. Blattnig, T.C. Slaba,
  "NUCFRG3: Light ion improvements to the nuclear fragmentation model", Nucl. Instrum. Meth. Phys. Res. A 678 (2012)
  21-32. Volume/pages verified from the reference list of Norbury et al., "Advances in Space Radiation Physics and
  Transport" (NTRS 20200002751, https://ntrs.nasa.gov/api/citations/20200002751/downloads/20200002751.pdf, sha256
  e606b79e…cd0dd); title/authors/pages also at https://manuscript.isc.ac/Inventory/10/2205961.htm and the APS DNP 2011
  abstract https://meetings-archive.aps.org/dnp/2011/nf/2/ (both fetched). DOI: UNVERIFIED (not printed on the pages
  fetched). Full text: NOT obtained (publisher paywall; a core.ac.uk copy returned HTTP 403 and was not pursued).
- What it provides (secondary descriptions only, full text not read): NUCFRG2 abrasion-ablation with the "simple light
  ion production model" replaced by a light-ion coalescence model plus Weisskopf-Ewing EMD (APS abstract; NTRS
  20200002751 §3.1). de Wet 2017 dissertation (below), p. 9: "The NUCFRG3 code was the first to separate coalescence
  into projectile and target contributions, but the coalescence calculation still averages over all impact parameters
  [1]. This model does not implement a thermodynamic consideration to calculate source emission radius, and instead
  relies only on the coalescence radius, projectile nucleon multiplicities, and the total proton cross section."
  So the NUCFRG3 form is an impact-parameter-AVERAGED inclusive coalescence (σ_A from σ_p^A and a momentum-space
  coalescence radius p0), not a per-channel (0,0) breakup rule. Printed p0 values and their fit data: UNVERIFIED
  (full text not obtained). NTRS 20200002751 says a "further correction to the light ion production channels was
  provided by integrating a coalescence model developed by PourArsalan and Townsend (2013)" (J. Phys. Conf. Ser. 420,
  012063), a thermodynamic coalescence model (evaluated in row C15).
- Parameter provenance (bounded by what was verified): DOI 10.1016/j.nima.2012.02.021 (verified via Crossref API,
  https://api.crossref.org/works?query.bibliographic=NUCFRG3…; issued 2012-06). Open access: none (OpenAlex
  `is_oa` false, `any_repository_has_fulltext` false; Semantic Scholar marks its OA link CLOSED). The OpenAlex
  reference list of the paper (83 works, https://api.openalex.org/works/doi:10.1016/j.nima.2012.02.021) contains the
  coalescence/central-collision sources Gutbrod 1976 (PRL 37 667), Nagamiya 1981 (PRC 24 971), Gosset 1977
  (PRC 16 629), Awes 1979/1981 (O+U 20 MeV/u), Auble 1983 (PRC 28 1552), Olson 1983, and among fragmentation data
  Golovchenko 2002 (= EXFOR O1044, our `calibration`), Zeitlin 2007 (= S3, our `evaluation`) and Zeitlin 2011
  (= S4, our `evaluation`). It contains NO Dudouet, Divay or De Napoli item, and cannot: NUCFRG3 (2012-06) predates
  Dudouet 2013, Dudouet 2014, Divay 2017 and De Napoli 2012 (PMB 57, Nov 2012). So no GANIL 95 MeV/u or LNS 62 MeV/u
  12C datum entered NUCFRG3 (established by chronology plus the reference list). Whether the coalescence p0 values
  come from Gutbrod/Nagamiya/Awes (Bevalac 250-2100 MeV/u, or 20 MeV/u O+U) and whether S3/S4 entered any NUCFRG3
  fit or only its validation: UNVERIFIED (full text not read).
- Notes from the first assessment (the verdict is in "C1 verdict" below):
  - the printed coalescence equations and p0 values are in the closed full text;
  - NUCFRG3 coalescence is impact-parameter averaged and inclusive (de Wet): it redistributes the total proton cross
    section into d/t/3He/α;
  - if S3/S4 (our evaluation sets) were used to fit any NUCFRG3 light-ion parameter, that is a lineage flag, not an R3
    violation (S3/S4 did not fire H1 and carry no α/p).
- Expected D1 effect (information only; from the coalescence principle σ_A ∝ C_A σ_p^A): coalescence converts free
  nucleons into clusters, so the model α/p rises most where the model emits many free nucleons (the r_P < r_T
  (0,0) branch, O target) and also rises where it is already α-rich (r_P ≥ r_T, C target) unless the dropped
  central region is restored. One coalescence step alone does not change the two radius branches differently.

- C1 settlement (2026-12-22, Codex REVIEW-5f117520; public sources only). Additional fetches:
  - NTRS full-text API search https://ntrs.nasa.gov/api/citations/search?q=NUCFRG3 (HTTP 200; 2 hits: the 2011 APS-DNP
    presentation 20200005597 and an unrelated 2016 EMD presentation). Searches for "coalescence NUCFRG light ion
    production", "light ion coalescence Adamczyk" and "Validation of nuclear models used in space radiation shielding
    applications" found no further NUCFRG3 coalescence document (HTTP 200).
  - Record https://ntrs.nasa.gov/api/citations/20200005597 and slides
    https://ntrs.nasa.gov/api/citations/20200005597/downloads/20200005597.pdf (HTTP 200, 17 pp., sha256 7706ea5a…d377):
    Adamczyk et al., "NUCFRG3: Light ion improvements to the nuclear fragmentation model", APS-DNP, 2011-10-29.
  - Semantic Scholar citation contexts
    https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/j.nima.2012.02.021/citations (HTTP 200; 50 citing works).
  - RAADFRG record https://aquila.usm.edu/fac_pubs/18811 (HTTP 200): Werneth, de Wet, Townsend, Maung, Norbury, Slaba,
    Norman, Blattnig, Ford, NIM B 502 (2021) 118-135, DOI 10.1016/j.nimb.2021.06.016. Abstract only; no NUCFRG3
    coalescence description; full text not open.
  - The PourArsalan 2012 dissertation (C15-D, already fetched), ch. 2-3 (PDF 18-23 / printed p. 10-15).
- What the public record establishes about the NUCFRG3 light-ion model:
  (1) Existence and kind. "replacement of the simple light ion production model with the coalescence model and improved
      EMD cross sections" (slides p. 4; NTRS abstract). The coalescence is "separate[d] … into projectile and target
      contributions, but the coalescence calculation still averages over all impact parameters"; it "relies only on the
      coalescence radius, projectile nucleon multiplicities, and the total proton cross section" (de Wet 2017, p. 9).
      Independent descriptions say the same ("a coalescence model to describe light ion production", citing context of
      the 2014 lunar radiation paper).
  (2) Output kind. Total (4π) light-ion yields only. NUCFRG predictions "are in the form of total yields and production
      cross sections. The model does not include the calculations of spectral or angular distributions" (PourArsalan
      2012, PDF 22-23 / p. 14-15, describing NUCFRG2/NUCFRG3). No light-ion kinematics are prescribed.
  (3) Magnitudes. NO public document reproduces the NUCFRG3 coalescence radii p0, their per-cluster values, their energy
      dependence or the data they were fitted to. The slides show no equation or parameter. PourArsalan (2012)
      supplies a separate, later radius estimator (C15) and states that NUCFRG2 already carried "a simple version of the
      coalescence model" for total yields (PDF 21 / p. 13).
  (4) What NASA compared. A light-ion validation database of "386 cross sections" that "sparsely populates the phase
      space of interest", scored by a median-uncertainty metric (slides p. 8-10, citing Norman & Blattnig, "Validation of
      nuclear models used in space radiation shielding applications", submitted to J. Comput. Phys. 2011; systems and
      references of the 386 not listed on the slides). Median uncertainty by beam energy (slide table): 0-300 MeV/n
      NUCFRG2 767 mb, NUCFRG3 721 mb; 300-1000 MeV/n 342 / 287 mb; > 1000 MeV/n 174 / 110 mb. Conclusion (slide p. 17):
      "For light ion production, it was observed that NUCFRG3 has a smaller median uncertainty than NUCFRG2, for most
      cases." No stated energy domain for the coalescence parameters; the lowest-energy bin carries the largest median
      uncertainty (information on the source's own validation state; not project data).
  (5) Fit lineage regarding the fired data: as established above (chronology, reference list), no Dudouet, Divay or De
      Napoli datum is possible. Whether Zeitlin 2007/2011 (S3/S4, our `evaluation`) are among the 386 light-ion cross
      sections or entered any fit is UNVERIFIED.
- C1 verdict (2026-12-22; independent-reviewer R2 ruling on Codex REVIEW-5f117520, Branch I): INADMISSIBLE on the
  public record. Transfer ground; the magnitude is unverified and not relied on.
  - Rule (section 0): A-8 (g) rule (1), "A correction is admissible only where its trigger fired, with form and magnitude
    fixed by a cited source or by `calibration`-role data". A-14 (4): "form and magnitude from a cited source or
    `calibration`-role data (rule R2; never from E1, never from a B2 excess, R3)". R2 is applied as in A-12 (0)(b) and
    A-12 addendum 1 (4): the step from the source to the model value must itself be in the source (A-12 rejected the
    "ΔA = 1 charge split by Z_P/A_P" as "NOT source-authorised" and a 16O factor transferred across targets as
    "uncited (R2)").
  - "Where its trigger fired" means the fired (hypothesis, projectile), H1-12C. A correction of the 12C α/p split need
    not act on any particular channel, so the absence of a central-channel rule in NUCFRG3 is NOT a ground.
  - Ground (R2, transfer). NUCFRG3's light-ion model is inclusive and averaged over impact parameter (de Wet 2017,
    p. 9), while this model's ion events are exclusive, Z/A-conserving channel partitions (ion_partition.py) with
    kinematics from ion_events.py. Applying NUCFRG3 coalescence here needs three choices the source does not make:
    - (a) the nucleon-yield input: NUCFRG3's own nucleon yields (not computed here; its abrasion differs from the
      TP-3533 transcription) or this model's table yields;
    - (b) which channels' nucleons coalesce (all free nucleons, abraded only, particular channels, projectile side only);
    - (c) a Z/A-conserving exclusive realisation of an inclusive σ_A (which partition candidates lose 2p + 2n to an α,
      with which weights).
    Each choice sets the corrected D1 value. Coalescence scales as σ_p^A, so (a) is strongly non-linear, and the
    windowed D1 depends on which channels gain α. The corrected value would therefore not be "fixed by a cited
    source". This ground does not depend on the unseen p0 values.
  - R3: SATISFIED (no Dudouet, Divay or De Napoli data; no reserved data; chronology and reference list).
  - Residual (stated): the ground falls only if the full text prints an exclusive, per-channel prescription that
    settles (a)-(c). That would contradict de Wet's description.
  - Caveats (not grounds):
    - Energy domain: the p0 sources in the reference list are Bevalac-energy and the stated domain is UNVERIFIED. If
      NUCFRG3 prints energy-independent p0 with no domain limit, use at 95 MeV/u would be a declared extrapolation, as
      for QUAL-7 (0047 §3) and K2 (A-13 (17)).
    - Kinematics: NUCFRG3 gives 4π totals only. Keeping the existing 0047 §4 light-piece kinematics is an
      implementation choice, although coalescence's p_A = A·p_p differs from the Goldhaber rule.
    - The source's own light-ion validation has its largest median uncertainty in the 0-300 MeV/n bin (721 mb).
  - Implementation note (not a ground): where in the TP-3533 channel set a correction would be booked (the
    full-disintegration (0,0) row, the r_P ≥ r_T missed region, or eq. (35) ablation) is part of choices (b)-(c).
- Reference request (NON-BLOCKING; it tests the residual and settles the magnitude provenance, but the verdict does not
  depend on it). Item: A.M. Adamczyk et al., "NUCFRG3: Light ion improvements to the nuclear fragmentation model",
  Nucl. Instrum. Meth. A 678 (2012) 21-32, DOI 10.1016/j.nima.2012.02.021 (closed access; no open copy found in
  OpenAlex, Semantic Scholar or NTRS). The copy should let us read and record, with page numbers:
  (a) the light-ion coalescence equation(s) as implemented: which inclusive quantities enter (total proton cross
      section, projectile and target nucleon multiplicities, abraded or ablated nucleons) and how coalesced nucleons are
      removed from the p and n yields;
  (b) the coalescence radius p0 (or equivalent coefficient) for d, t, 3He and 4He, with any dependence on energy,
      projectile or target;
  (c) the provenance of (b): adopted from which publications (e.g. Gutbrod 1976, Nagamiya 1981, Awes 1979/1981) or
      fitted to which data (systems, energies, references);
  (d) the stated energy and system domain of the light-ion model;
  (e) the light-ion validation set (the "386 cross sections"): systems, energies and references, in particular any
      12C-projectile data at ≤ 150 MeV/u and whether Zeitlin 2007/2011 are included;
  (f) whether any spectral or angular (kinematic) prescription for light ions is given;
  (g) the treatment of the r_P ≥ r_T missed region and of the eqs. (38)-(39) single-nucleon rule in NUCFRG3, i.e.
      whether NUCFRG3 changes them.
  Optional companion: R.B. Norman, S.R. Blattnig, "Validation of nuclear models used in space radiation shielding
  applications", J. Comput. Phys. (2013) (journal details UNVERIFIED), for the light-ion database. Only an exclusive,
  per-channel prescription under (a)/(g) would reopen C1 (residual); the other items are provenance information.

### C1b. RAADFRG coalescence (de Wet 2017 dissertation; Werneth et al. 2021 NIM B) - found in the search
- Citation: W.C. de Wet, "Nuclear Fragmentation Cross Section Modeling for Space Radiation Applications", PhD
  dissertation, University of Tennessee, Dec 2017; landing https://trace.tennessee.edu/utk_graddiss/4836, PDF
  https://trace.tennessee.edu/bitstreams/f8bfdadb-e393-4a4b-a9f1-f739ac031ce6/download (85 pp., md5
  8e23eeb9a502cd672995d720f90263b3 = repository checksum, sha256 93bb85a0…dff8e). RAADFRG journal paper: Werneth, de
  Wet, Townsend et al., NIM B (2021) (search-result snippet only; volume/pages UNVERIFIED).
- Provides: per-abrasion-channel coalescence of abraded nucleons in the projectile rest frame (eq. 3.23, adapted
  from NUCFRG3 ref. [1] "to be implemented separately for each abrasion channel"), with a printed coalescence-radius
  parametrisation eq. (3.37): P0 = <238.95, 310.5, 346.95, 453.6> MeV/c × A_other^-0.206 × A_parent^-0.172 for
  (Z,N) = d, t, 3He, α. Parameters printed.
- Provenance: fitted to total light-ion yields of 12C and 16O at 290-2100 MeV/u on Be, C, Al, Cu, Pb (Olson et al.
  [38], LBL; Figs. 4.5-4.12). The author states: "No physical justification is claimed for this parameterization
  beyond sufficient reproduction of experimentally measured cross section data", "values that yield reasonable
  agreement with experimental data with one model will likely not perform as well when implemented using another
  formalism", and "It is not clear however, how well this parameterization will hold for systems with beam energies
  less than 100 MeV/A". No Dudouet/De Napoli/Divay data (none cited in the fit; Dudouet not in the bibliography,
  grep-verified on the extracted text).
- Admissibility: INADMISSIBLE (R2). Ground: the source disclaims transfer. The author states that the
  parametrisation is formalism-specific ("values that yield reasonable agreement … with one model will likely not
  perform as well when implemented using another formalism") and that it is untested "for systems with beam energies
  less than 100 MeV/A". So the source fixes no magnitude for this model at 95 MeV/u (ruling item 2: a domain ground
  where the source disclaims transfer). Applying it here would also need the uncited transfer choices (a)-(c) of C1
  (nucleon input, which nucleons coalesce, exclusive realisation). R3: clean.
- Expected D1 effect (information only): as C1; not quantifiable without the RAADFRG abrasion.

### C2. Norbury NASA TPs (titles verified)
- C2a: J.W. Norbury, "Light Ion Double-Differential Cross Sections for Space Radiation", NASA/TP-2018-220077, July 2018;
  https://spaceradiation.larc.nasa.gov/nasapapers/NASA-TP-2018-220077.pdf (sha256 2b538ef2…bcf9).
  Provides: Lorentz-invariant DDCS of d/t/3He/α by coalescence scaling E_A d3σ_A/dp_A3 = C_A (E_p d3σ_p/dp_p3)^A,
  p_A = A p_p (eq. 4, after Nagamiya et al. 1981), C_A = c_A / V^(A-1) (eq. 28), V = 4/3 π R3, R = a(A_P^1/3 + A_T^1/3)
  + b (eq. 29, a, b from Nagamiya); c_A fixed from the observed C_A of Ar(800 MeV/n)+KCl (eq. 30, Table 7); proton
  input = a 3-source thermal model (projectile, central fireball, target) with two adjustable temperatures, fireball
  Θ_C = 110 MeV and spectators Θ_P = Θ_T = 35 MeV (Table 3; "based on best fits to the data"), normalised to NUCFRG3
  total proton σ (Table 2). Parameters printed.
  Provenance: Bevalac data only: Nagamiya et al. 1981 Ar+KCl and C+C at 800 MeV/n (47 data sets, Table 4); C_A
  observed at 400/800 MeV/n (Table 5). No Dudouet/De Napoli/Divay (grep of the extracted text: no hit).
- C2b: J.W. Norbury, "Double-Differential FRaGmentation (DDFRG) Models for Proton and Light Ion Production in High
  Energy Nuclear Collisions Valid for Both Small and Large Angles", NASA/TP-2020-5001740, May 2020;
  https://spaceradiation.larc.nasa.gov/nasapapers/NASA-TP-2020-5001740Corrected.pdf (sha256 7549024f…4691).
  Provides: 4-source (projectile, fireball, target, direct knockout) proton model and a "hybrid coalescence" model
  (eq. 17) with source weights w_P, w_C, w_T, w_D (Tables 4-5: heavy-ion projectiles A_P ≤ 20: w_P = 2/3/3.5 for
  d/t,h/α, w_C = w_T = 1, w_D = 0.2/0.2/0.4), c̃_A (Table 3), radius constants (Table 6), temperatures as TP-2018.
  Parameters printed. Provenance: Nagamiya 1981 (800 MeV/n Ar+KCl, C+C, large angles) and Anderson et al. (C+C and
  α+C at 1.05 GeV/n, small angles); the report lists "Tune model parameters to obtain best fits to all data" as future
  work. No Dudouet/De Napoli/Divay (grep: no hit).
- Admissibility (C2a, C2b): INADMISSIBLE (R2). Grounds:
  - (i) No definite value at 95 MeV/u. The thermal-source parameters (Θ_C, Θ_P = Θ_T, source weights w) were fixed at
    0.8-1.05 GeV/n, and neither report gives an energy dependence. Moreover the fireball temperature Θ_C = 110 MeV is
    physically inapplicable at 95 MeV/u: it exceeds the centre-of-mass kinetic energy available per nucleon
    (≈ 23 MeV for 12C + 12C at 94.6 MeV/u, the T_mid of D1). The light-ion yields depend on the proton DDCS through
    the A-th power, so the source gives no definite light-ion value at 95 MeV/u (ruling item 2: physical
    inapplicability, not mere extrapolation).
  - (ii) Transfer. The models are inclusive DDCS scaled from proton spectra. Applying them to this exclusive,
    Z/A-conserving event model needs the uncited choices (a)-(c) of C1.
  - R3: clean (no Dudouet).
  - Usable as a cited QUALITATIVE source for the physics statement that central-collision light ions come from a
    fireball source at intermediate rapidity (C2a §3, Fig. 1).
- Expected D1 effect (information only): a fireball source at intermediate rapidity moves central-collision nucleons
  to lower laboratory energies and wider angles, so the model's windowed proton yield from the (0,0) branch (O target)
  falls and its α/p rises; no effect on the C target (no (0,0) row for r_P = r_T).

### C3. TP-3533 eqs. (33)-(37) applied to the central (ΔA ≥ A_P - 0.5) cells (zero-parameter ENG extension)
- Citation: J.W. Wilson, J.L. Shinn, L.W. Townsend, R.K. Tripathi, F.A. Cucinotta, F.F. Badavi, S.Y. Chun, J.W. Norbury,
  C.J. Zeitlin, L. Heilbronn, J. Miller, "NUCFRG2: A semiempirical nuclear fragmentation model", NASA TP-3533 (1995)
  (= the construction source of 0047; cached object b92c9921…). Checked through the committed two-reader transcription
  validation/results/nuclear/v3-009/nucfrg2-equations.md (eqs. (33)-(39), "Range/missed regions") and
  validation/plans/v3-009/nucfrg2-missed-region-check.md §1 (page image read 2026-12-08). Not re-fetched today.
- What it provides: eq. (33) Z_abr = Z_P Δ_abr/A_P; (34) Z_abl = ΔZ - Z_abr; (35) N_α = min[Int(Z_abl/2), Int(A_abl/4)];
  (36)-(37) N_p, N_n by conservation. No free parameter. For the missed region the TP prints a DIFFERENT, explicit rule:
  "it is assumed that the projectile disintegrates into single nucleons if r_P < r_T then (38) N_p = Z_P, (39) N_n =
  A_P - Z_P. Otherwise, this missed region is ignored."
- Provenance: no fit; it is the TP's own partition rule for ΔA ≤ A_P - 1.
- Is it "cited for that use"? NO. The source explicitly prescribes eqs. (38)-(39) (r_P < r_T) or omission
  (r_P ≥ r_T) for exactly these cells, so applying (33)-(37) there contradicts the printed text.
- Admissibility: INADMISSIBLE under R2 (not source-authorised; same reasoning as the A-12 (0)(b) rejection of the
  "ΔA = 1 charge split by Z_P/A_P", plan l.1139, and the A-12 addendum 1 (4) "uncited (R2)" rejection). R3 clean.
- Expected D1 effect (information only; reasoning from the form, nothing computed): in the central cells Δ_abr is
  large (max Δ_abr(r) ≈ 9.4-10.2 for C+C/C+O, validation/plans/v3-009/nucfrg2-missed-region-check.md §2), so
  A_abl ≈ A_P - Δ_abr ≈ 2-3 and eq. (35) gives N_α ≈ 0; the abraded nucleons stay free nucleons. On the C target the
  restored central cells would add free nucleons, lowering the model α/p; on the O target the (0,0) row would be
  replaced by a similarly nucleon-dominated partition.

### C4. Classical coalescence parameters (Gutbrod 1976; Nagamiya 1981)
- C4a: H.H. Gutbrod, A. Sandoval, P.J. Johansen, A.M. Poskanzer, J. Gosset, W.G. Meyer, G.D. Westfall, R. Stock,
  "Final-State Interactions in the Production of Hydrogen and Helium Isotopes by Relativistic Heavy Ions on Uranium",
  PRL 37 (1976) 667-670, DOI 10.1103/PhysRevLett.37.667 (Crossref verified; abstract via OpenAlex
  https://api.openalex.org/works/doi:10.1103/physrevlett.37.667). Provides: coalescence of cascade nucleons,
  σ_A from the A-th power of the proton spectrum with a momentum-space radius p0 (Butler-Pearson /
  Schwarzschild-Zupančič form). Data: 20Ne on U at 250, 400, 2100 MeV/u and 4He on U at 400 MeV/u (abstract). The
  numeric p0 (commonly quoted ≈ 130 MeV/c) is UNVERIFIED (full text not fetched).
- C4b: S. Nagamiya, M.-C. Lemaire, E. Moeller, S. Schnetzer, G. Shapiro, H. Steiner, I. Tanihata, "Production of pions
  and light fragments at large angles in high-energy nuclear collisions", PRC 24 (1981) 971-1009,
  DOI 10.1103/PhysRevC.24.971 (Crossref verified; abstract via OpenAlex). Provides: observed coalescence coefficients
  C_A and interaction radii "typically 3-4 fm" (Table VIII; the C_A values are re-printed in Norbury TP-2018 Table 5,
  fetched). Data: Ne+NaF/Cu/Pb at 400 MeV/u; C+C, C+Pb, Ne+NaF/Cu/Pb, Ar+KCl, Ar+Pb at 800 MeV/u; Ne+NaF/Pb at
  2.1 GeV/u; p+A at 0.8 and 2.1 GeV; angles 10°-145° (large angles). The abstract states that "the yield ratio of
  composite fragments to protons strongly depends on the projectile and target masses and the beam energy".
- Provenance vs 95 MeV/u: NOT obtained at 95 MeV/u-class energies (lowest 250 MeV/u, U target; 400 MeV/u for
  Nagamiya). No Dudouet/De Napoli/Divay (they postdate by 30+ years).
- Admissibility: INADMISSIBLE (R2). Grounds:
  - (i) The source disclaims transfer. Nagamiya et al. report that "the yield ratio of composite fragments to protons
    strongly depends on the projectile and target masses and the beam energy". Their C_A / p0 values (≥ 250-800 MeV/u,
    heavy or U-target systems) therefore fix no value for 12C + H/C/O at 95 MeV/u (ruling item 2).
  - (ii) Transfer: the form is inclusive (mid-rapidity, large angle), so the uncited choices (a)-(c) of C1 are needed.
  - R3: clean.
- Expected D1 effect (information only): as C1 (model α/p rises where the model emits many free nucleons).

### C5. Participant-spectator fireball kinematics (Westfall 1976; Gosset 1977) for the (0,0) row momenta
- C5a: G.D. Westfall, J. Gosset, P.J. Johansen, A.M. Poskanzer, W.G. Meyer, H.H. Gutbrod, A. Sandoval, R. Stock,
  "Nuclear Fireball Model for Proton Inclusive Spectra from Relativistic Heavy-Ion Collisions", PRL 37 (1976)
  1202-1205, DOI 10.1103/PhysRevLett.37.1202 (Crossref + OpenAlex abstract). Provides: the nucleons "mutually swept
  out from the target and projectile form a hot quasiequilibrated fireball which decays as an ideal gas"; fitted "without
  any adjustable parameters" to proton spectra of 20Ne at 250/400 MeV/u and 4He at 400 MeV/u on U. Form is
  parameter-free (geometry gives participant numbers; momentum and energy conservation give the fireball velocity and
  temperature).
- C5b: J. Gosset, H.H. Gutbrod, W.G. Meyer, A.M. Poskanzer, A. Sandoval, R. Stock, G.D. Westfall, "Central collisions
  of relativistic heavy ions", PRC 16 (1977) 629-657, DOI 10.1103/PhysRevC.16.629 (Crossref + OpenAlex abstract).
  Data: 4He and 20Ne on Al and U, 0.25-2.1 GeV/u, 25°-150°. Finds two sources, the high-temperature one "propagating
  at a velocity intermediate between target and projectile"; light-cluster emission discussed with statistical models.
- Provenance: Bevalac ≥ 250 MeV/u; no Dudouet/De Napoli/Divay.
- Admissibility: INADMISSIBLE (R2). Ground (transfer, uncited step):
  - The fireball is the set of geometric participants from BOTH projectile and target, with a velocity and
    temperature fixed by that combined set.
  - This model's exclusive partitions book no target participants and do not identify a participant set. Deciding
    which of the model's nucleons receive fireball kinematics (the full-disintegration channel only, all abraded
    nucleons, or projectile participants per channel), and how target participants enter, is a choice the source does
    not make.
  - That choice sets the windowed D1 value (4°-39°, > T_mid), so the corrected value would not be fixed by the cited
    source (A-12 (0)(b) reading of R2).
  - R3: clean.
  - Caveats (not grounds): the parameter-free form gives a definite temperature and velocity at 95 MeV/u, so its use
    below the tested ≥ 250 MeV/u is a declared extrapolation (ruling item 2); the equilibrium assumption is physically
    questionable there. The form changes kinematics only, not cluster content; this is information, not a rule
    criterion.
- Expected D1 effect (information only): O target: (0,0) nucleons move from beam velocity to mid-rapidity, so the
  model's windowed proton yield falls and its α/p rises, while its windowed α yield is unchanged (kinematics only).
  C target: none.

### C6. Fermi break-up of the excited projectile (Fermi 1950; Épherre-Gradsztajn 1967; Geant4 G4FermiBreakUp) and SMM
- Citations: E. Fermi, "High Energy Nuclear Events", Prog. Theor. Phys. 5 (1950) 570-583, DOI 10.1143/ptp/5.4.570;
  J. Épherre, E. Gradsztajn, "Calcul de la spallation de 12C et 16O par des protons de 70 à 200 MeV", J. Phys. 28
  (1967) 745-751, DOI 10.1051/jphys:019670028010074500; J.P. Bondorf, A.S. Botvina, A.S. Iljinov, I.N. Mishustin,
  K. Sneppen, "Statistical multifragmentation of nuclei", Phys. Rep. 257 (1995) 133-221, DOI
  10.1016/0370-1573(94)00097-M; A.S. Botvina, A.S. Iljinov, I.N. Mishustin, Nucl. Phys. A 475 (1987) 663-686, DOI
  10.1016/0375-9474(87)90232-6 (all Crossref-verified metadata; full texts not read). Geant4 Physics Reference Manual,
  "Fermi break-up simulation for light nuclei",
  https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/hadronic/FermiBreakup/FermiBreakSim.html
  (fetched): Z < 9, A < 17; fragments n, p, d, t, α and unstable 5He, 5Li, 8Be, 9B in ground or low-lying states;
  channel weight W ∝ S_n G_n (V/Ω)^(n-1) … E_kin^(3n/2-5/2); free parameters κ = V/V0 = 6 and r0 = 1.3 fm; the
  excitation energy U is an INPUT from an upstream model; Kopylov n-body phase-space kinematics; cites Fermi 1950,
  Épherre & Gradsztajn 1967, Bondorf 1995, Ajzenberg-Selove level compilations.
- What it provides: 3α, 8Be + α, α + light nuclei and nucleon channels of excited 12C by phase space, given U.
- Provenance: κ and r0 are model constants (fit provenance UNVERIFIED); level data from evaluated compilations; no
  Dudouet/De Napoli/Divay fit known (UNVERIFIED for Geant4 tuning history).
- Admissibility: INADMISSIBLE (R2). Ground: missing quantity.
  - The channel mix depends entirely on U, the excitation energy of the breaking-up system. No candidate source
    supplies U for any system in this model.
  - TP-3533 excites only prefragments (eqs. (16)-(23)); the full-disintegration channel has no prefragment, and 0047 §4
    defines no U. Any U prescription would be uncited, and U sets the corrected D1.
  - Lineage: G4FermiBreakUp is part of G4ExcitationHandler, which de-excites the QMD prefragments in the TOPAS
    acceptance target; a Geant4-derived form is excluded for the default table and arm A (0047 l.137-138; 0048 §2.7
    l.293-296). A literature (non-Geant4) implementation from Fermi 1950 / Épherre 1967 is not formally excluded, but it
    still needs the uncited U.
  - SMM: same U dependence (caveat: designed for A ≳ 20-200 systems at E*/A ≈ 2-10 MeV).
  - R3: clean.
- Expected D1 effect (information only): strongly U-dependent. At low U (≲ 3 MeV/u) 12C* → 3α / 8Be + α (model α/p
  up sharply); at the U of a fully participant system (tens of MeV/u) phase space favours nucleons and d/t (model α/p
  low). Even the sign of the change on the O target is not fixed without the uncited U; no C-target effect unless the
  r_P = r_T branch is also changed.

### C7. De Napoli et al. 2012 (and two further independent 12C thin-target sets found in this search)
- C7a: M. De Napoli, C. Agodi, G. Battistoni, A.A. Blancato, et al., "Carbon fragmentation measurements and validation
  of the Geant4 nuclear reaction models for hadrontherapy", Phys. Med. Biol. 57 (2012) 7651, DOI
  10.1088/0031-9155/57/22/7651, published 2012-11-02 (OpenAlex record and abstract,
  https://api.openalex.org/works/doi:10.1088/0031-9155/57/22/7651; OA repository copy listed at
  http://hdl.handle.net/2108/77925 and https://art.torvergata.it/bitstream/2108/77925/2/FrammCatania.pdf, NOT fetched,
  licence UNVERIFIED). Content (abstract): DDCS and angular distributions of secondary fragments from 12C at 62 MeV/u
  on a thin CARBON target (INFN-LNS); compared with Geant4 BIC and QMD. Isotope resolution and angular range: search
  snippets mention 4He/6Li/7Li/7Be at 8.6° and proton DDCS at several angles (UNVERIFIED). Values NOT viewed.
- C7b (new): G. Guo, G. Casini, B.H. Sun, S. Barlini, et al. (34 authors, FAZIA), "Measurement of the forward angle
  12C+12C fragmentation differential cross sections at 62 MeV/nucleon", arXiv:2609.03636 (v1 2026-09-03), related DOI
  10.1103/g18c-kwp9 (journal UNVERIFIED), CC BY 4.0; 2° ≤ θ_lab ≤ 8°, Z = 1-6 (abs page
  https://arxiv.org/abs/2609.03636 fetched for metadata only; values NOT viewed).
- C7c (new): Z. Gao, X. Zhang, Y. Ju, et al. (IMP-CAS), "Nuclear reaction measurements of 80.5 MeV/u 12C beam
  bombarding on C, W, Cu, Au, Pb targets", arXiv:2106.00983 (2021), arXiv non-exclusive licence; telescopes at 30°,
  60°, 120° (abs page fetched for metadata only; values NOT viewed).
- Provenance/role: independent groups, not the Dudouet/GANIL experiment; no role assigned in the registry; never seen
  with a model value. None provides a FORM; they are data.
- Admissibility as a correction source: as data they could only enter as `calibration` (a new acquisition with
  prospectively assigned role), and calibration needs a frozen form to calibrate; no admissible form exists (C1-C6),
  so calibration-role use is INADMISSIBLE now (R2: an uncited one-parameter "α fraction of the central region" fitted
  to them would be a new, uncited form). They are also C-target only (no O/water node: the fired water-relevant node
  is O), 62-80.5 MeV/u, and C7a/C7b cover forward angles < 20° / ≤ 8°.
- Recommended role: `evaluation` for a prospectively frozen held-out discriminator of any LATER α/p correction (C7a
  or C7b, 12C + C, α/p above T_mid in the paper's acceptance, graded once with the A-14 d-rule form). C7b overlaps
  the D1 window only partly (θ ≤ 8° vs 4°-39°). C7c is at 30°-120°, mostly target-like/mid-rapidity emission
  (a possible discriminator for participant kinematics, C5). Acquire and assign roles BEFORE any model value.
- Expected D1 effect (information only): none (data, not a form).

### C8. Divay et al. 2017
- Citation: C. Divay, J. Colin, D. Cussol, C. Finck, et al., "Differential cross section measurements for hadron
  therapy: 50 MeV/nucleon 12C reactions on H, C, O, Al, and natTi targets", PRC 95 (2017) 044602, DOI
  10.1103/PhysRevC.95.044602, published 2017-04-04 (OpenAlex abstract; OA PDF listed at
  https://link.aps.org/pdf/10.1103/PhysRevC.95.044602, NOT fetched; licence UNVERIFIED). GANIL, March 2015 run, same
  collaboration and technique as Dudouet 2013/2014; energy and angular distributions on H, C, O. Values NOT viewed.
- Provenance/role: a separate experiment (other run, other energy) of the same group, so not the acquisition that fired
  H1 (R3 not violated by acquisition identity), but it shares technique and systematic-error model with E1/S1
  (target subtraction for H and O; same telescope set-up), so any use carries the "same-technique" label (as K2's
  "same-technique" label, A-13 (1)). EXFOR status UNVERIFIED.
- Admissibility as a correction source: INADMISSIBLE now for the same reason as C7 (data without an admissible form;
  an uncited form fitted to it fails R2); additionally, calibrating on the same technique that fired H1 would make the
  H1 correction non-independent of the technique's systematics. Recommended role: `evaluation`, "same-technique",
  for a later held-out discriminator (it has the O target, unlike C7).
- Expected D1 effect (information only): none (data).

### C9. Geant4 models (QMD, BIC, INCL, G4ExcitationHandler / Fermi break-up)
- Sources: 0047 §3 l.137-138 (Geant4 QMD/BIC/INCL tables excluded as construction because the acceptance reference is
  TOPAS g4ion-QMD); decision 0048 §2.7 (decisions/0048-fragmentation-event-library.md l.293-296): the exclusion "stays
  in force for the default table and for arm A"; superseded only for an explicitly selected, lineage-labelled library
  arm, after the campaign-3 seal (0048 l.17-24, FG-1).
- Admissibility: INADMISSIBLE as a form or magnitude for the default table / arm A (construction exclusion; circular
  with the TOPAS acceptance target). Any use belongs to a 0048 library arm with its own lineage statement, never to
  the A-15 disposition. (De Napoli 2012 itself reports both BIC and QMD disagreeing with data at 62 MeV/u, abstract.)
- Expected D1 effect (information only): not assessed (excluded).

### C10. Other sources cited for 12C light fragments at 50-400 MeV/u
| source | content | classification |
|---|---|---|
| Toshito et al., PRC 75 (2007) 054606 | 12C charge-changing partials ΔZ = 1-3 in water/C (calibration of d882c587) | `calibration`; NO α/p, no light-fragment yields; provides no form. Not a candidate. |
| EXFOR O1044 (Golovchenko et al. 2002) | 12C σ_cc and partials by fragment Z ≥ 3 | `calibration`; no Z = 1/2 information. Not a candidate. |
| Zeitlin 2007 (S3), Zeitlin 2011 (S4) | heavy-fragment σ at 0°; S4 Table XI He coincidences for 16O | `evaluation` (consumed); no 12C α/p in a 4°-39° window; never calibrate (R4). |
| Dudouet 2014 (S2 / O2218) | 12C 95 MeV/u, 0° | `evaluation`/RESERVED (A-14 (8)); same experiment family as the fired data; excluded (R3, R4). |
| Haettner et al., PMB 58 (2013) 8265 (S6; DOI UNVERIFIED) | thick water, 12C 200/400 MeV/u, H/He yields vs depth, 0-10° | not acquired; thick target: needs transport, gives no form (plan S6). Candidate held-out `evaluation` set for campaign-level Z = 1/2 build-up, not an α/p form. INADMISSIBLE as form. |
| Matsufuji et al., PMB 48 (2003) 1605, DOI 10.1088/0031-9155/48/11/309; PMB 50 (2005) 3393, DOI 10.1088/0031-9155/50/14/014 | thick water, therapeutic 12C; fragment yields/spatial distributions | thick target, transport-dependent; no form. INADMISSIBLE as form; possible `evaluation`. Content beyond titles UNVERIFIED. |
| Gunzert-Marx et al., NJP 10 (2008) 075003, DOI 10.1088/1367-2630/10/7/075003 | 12C 200 MeV/u in water: secondary fragment spectra/angles and dose contributions | thick target; no form. INADMISSIBLE as form; possible `evaluation`. Content beyond title UNVERIFIED. |
| Rovituso et al., PMB 62 (2017) 1310, DOI 10.1088/1361-6560/aa5302 (S7) | 4He 120/200 MeV/u in water/PMMA | wrong projectile for H1-12C; thick target. Not a candidate. |
| Toppi et al., PRC 93 (2016) 064601 (FIRST, GSI) | 12C 400 MeV/u on a thin GOLD target | Au target (0047 l.687 citation check); not H/C/O; no form. Not a candidate. |
| Divay 2017, De Napoli 2012, FAZIA 2026, IMP 2021 | see C7, C8 | data, no form. |

### C11. QMSFRG (Cucinotta et al., quantum multiple-scattering fragmentation model)
- Citations: F.A. Cucinotta, J.W. Wilson, R.K. Tripathi, L.W. Townsend, "Microscopic fragmentation model for galactic
  cosmic ray studies", Adv. Space Res. 22 (1998) 533-537, DOI 10.1016/S0273-1177(98)01075-8; F.A. Cucinotta, M.-H.Y.
  Kim, S.I. Schneider, D.M. Hassler, "Description of light ion production cross sections and fluxes on the Mars surface
  using the QMSFRG model", Radiat. Environ. Biophys. 46 (2007) 101-106, DOI 10.1007/s00411-007-0099-y (both
  Crossref/OpenAlex metadata verified 2026-12-22; no abstract or full text read).
- Provides: a microscopic (multiple-scattering) abrasion model with de-excitation and, per the 2007 title, light-ion
  production cross sections. The light-ion mechanism (coalescence / cluster knockout) and its parameter values and fit
  data are UNVERIFIED (full texts not read). No open NASA implementation or table was found in this search.
- Provenance: predates Dudouet 2013, Divay 2017 and De Napoli 2012 (1998, 2007), so no GANIL/LNS 12C datum entered its
  published form (chronology); later QMSFRG versions UNVERIFIED.
- Admissibility: INADMISSIBLE (R2). Ground: different formalism (transfer). QMSFRG's light-ion yields are outputs of
  its own quantum-multiple-scattering abrasion and de-excitation chain. Carrying them into this TP-3533-based exclusive
  partition needs the uncited choices (a)-(c) of C1, or replacement of the model; taking its outputs as a table is the
  decision-0048 library route, not a cited correction of the transcribed model. R3: clean by chronology. Caveat: its
  light-ion parameters and domain could not be verified (full texts not read).
- Expected D1 effect (information only): not assessable without the model.

### C12. CEM03.03 / LAQGSM03.03 (Mashnik et al.)
- Citation: S.G. Mashnik, K.K. Gudima, R.E. Prael, A.J. Sierk, M.I. Baznat, N.V. Mokhov, "CEM03.03 and LAQGSM03.03 event
  generators for the MCNP6, MCNPX and MARS15 transport codes", ICTP-IAEA Workshop on Model Codes for Spallation
  Reactions (Trieste 2008), LANL report LA-UR-08-2931, arXiv:0805.0751 (abs page https://arxiv.org/abs/0805.0751
  fetched 2026-12-22; the author list and report number are from memory and UNVERIFIED on that page; the abstract
  confirms "evaporation, fission, coalescence, and Fermi breakup models used by the latest versions of our CEM03.03 and
  LAQGSM03.03 event generators"). Related: S.G. Mashnik, "Possible Improvements to MCNP6 and its CEM/LAQGSM
  Event-Generators", LANL (2015), DOI 10.2172/1207753 (Crossref metadata).
- Provides: LAQGSM (nucleus-nucleus) = Los Alamos quark-gluon string model cascade, plus coalescence of cascade
  nucleons into d/t/3He/α (momentum-space coalescence radii), plus preequilibrium, GEM2 evaporation and Fermi break-up
  of light excited residues. The radius values, the Fermi break-up mass limit and their fit data are UNVERIFIED (full
  text not read).
- Provenance: event generator tuned on broad nucleon- and nucleus-induced data. Whether any 12C 50-100 MeV/u
  light-fragment data entered is UNVERIFIED; the 2008 version predates Dudouet/Divay/De Napoli.
- Admissibility: INADMISSIBLE (R2). Grounds:
  - (i) Transfer / different formalism. Its coalescence input is the LAQGSM cascade nucleon phase space, which
    TP-3533 does not produce, so the choices (a)-(c) of C1 are needed.
  - (ii) Missing quantity. Its Fermi break-up needs an excitation energy that the transcribed model does not define
    (C6).
  - Taking generator outputs would be a library-arm route, not a cited correction. Lineage: an independent (non-Geant4)
    generator, so not excluded by 0048 §2.7.
  - R3: clean for the 2008 version.
- Expected D1 effect (information only): not assessable without the generator.

### C13. ABRABLA / ABLA07 (Gaimard-Schmidt 1991; Kelić, Ricciardi, Schmidt 2008)
- Citations: J.-J. Gaimard, K.-H. Schmidt, "A reexamination of the abrasion-ablation model for the description of the
  nuclear fragmentation reaction", Nucl. Phys. A 531 (1991) 709-745, DOI 10.1016/0375-9474(91)90748-U (Crossref
  verified); A. Kelić, M.V. Ricciardi, K.-H. Schmidt, "ABLA07 - towards a complete description of the decay channels of
  a nuclear system from spontaneous fission to multifragmentation", ICTP-IAEA Workshop (Trieste 2008), arXiv:0906.4193
  (abs page fetched 2026-12-22).
- Provides: an abrasion-ablation model (ABRABLA) with a statistical de-excitation code (ABLA07). The abstract states
  that it treats very asymmetric binary splits, multifragmentation in lighter systems and fission. Its light-particle
  and IMF channels and the excitation-energy prescription (≈ 27 MeV per abraded nucleon in Gaimard-Schmidt;
  UNVERIFIED value) are not verified from the text.
- Provenance: "guided by a recent experimental campaign on the nuclide distributions measured at GSI, Darmstadt" (heavy
  residues from relativistic heavy-ion fragmentation and spallation, ≥ several hundred MeV/u), "one set of model
  parameters ... for all systems and energies" (abstract). No GANIL/LNS 12C light-fragment data (UNVERIFIED for later
  ABLA versions; ABLA07 predates them).
- Admissibility: INADMISSIBLE (R2). Ground: transfer / different formalism. ABRABLA's excitation energy is defined
  per abraded nucleon within its own abrasion geometry, and ABLA07 de-excites the resulting prefragment. Using either
  inside the TP-3533 partition needs choices the source does not make (which channels' prefragments get which
  excitation, and how the ABLA07 output is mapped onto Z/A-conserving partition candidates), and these set the
  corrected D1. R3: clean. Caveat (not a ground): ABLA07 uses "one set of model parameters … for all systems and
  energies", so it gives a definite value at 95 MeV/u; its validation on heavy residues at relativistic energies makes
  that a declared extrapolation.
- Expected D1 effect (information only): depends on the excitation energy given to the (0,0) system (as C6).

### C14. Sihver 1993 and EPAX (Sümmerer-Blank 2000)
- Citations: L. Sihver, C.H. Tsao, R. Silberberg, T. Kanai, A.F. Barghouty, "Total reaction and partial cross section
  calculations in proton-nucleus (Z_t ≤ 26) and nucleus-nucleus reactions (Z_p and Z_t ≤ 26)", PRC 47 (1993) 1225,
  DOI 10.1103/PhysRevC.47.1225; K. Sümmerer, B. Blank, "Modified empirical parametrization of fragmentation cross
  sections", PRC 61 (2000) 034607, DOI 10.1103/PhysRevC.61.034607 (Crossref and OpenAlex abstracts, 2026-12-22).
- Provides: Sihver: σ_R formulas for nucleus-nucleus reactions "above ≈ 100 MeV/nucleon" and projectile-fragment
  partial cross sections "from the Z of the projectile down to Z = 2" by scaling proton-nucleus systematics (abstract).
  EPAX: empirical parametrisation of residue (fragment) cross sections from GSI/FRS data, emphasising "fragmentation
  yields close to the projectile" (abstract). Neither gives Z = 1 (proton) yields, so neither gives α/p. Neither
  gives light-fragment kinematics.
- Provenance: Sihver fitted to relativistic fragmentation data (≥ 100 MeV/u); EPAX to high-energy (GSI/FRS,
  ≥ several hundred MeV/u) residue data, mainly heavier projectiles. No Dudouet data (chronology).
- Role in the project: Sihver is registered as "report-only theory" (0047 §12) and was the fallback construction
  route (b) (0047 §3); EPAX is not registered.
- Admissibility: INADMISSIBLE (R2). Ground: missing quantity. Neither source gives proton yields or α/p (Sihver: partials
  from Z_P down to Z = 2; EPAX: residues near the projectile), so no α/p correction is fixed by them. R3: clean.
  Caveat: EPAX is parametrised on high-energy residue data.
- Expected D1 effect (information only): none derivable (no Z = 1 prediction).

### C15. PourArsalan-Townsend thermodynamic coalescence model (2012 dissertation; 2013 paper), the stated follow-on correction to NUCFRG3
- Citations and fetches (all 2026-12-22):
  - C15-P: M. PourArsalan, L.W. Townsend, "Emitted High Energy Light Particle Data Base Development Using a
    Thermodynamic Coalescence Model", J. Phys.: Conf. Ser. 420 (2013) 012063 (NN2012), DOI 10.1088/1742-6596/420/1/012063
    (Crossref verified). Full text https://iopscience.iop.org/article/10.1088/1742-6596/420/1/012063/pdf, HTTP 200,
    11 pp., sha256 0385f010…e879; free to read, "Published under licence by IOP Publishing Ltd"; reuse licence
    UNVERIFIED, cited only.
  - C15-D: M. PourArsalan, "Secondary Light Particle Data Base Development Using a Thermodynamic Coalescence Model",
    PhD dissertation, University of Tennessee, 2012 (major professor L.W. Townsend). Landing page
    https://trace.tennessee.edu/utk_graddiss/1420 (HTTP 200; redirects to
    https://trace.tennessee.edu/entities/publication/89c5b273-39b7-4e2c-ba98-bf4bc5ac9552). Full text
    https://trace.tennessee.edu/bitstreams/d1c07ba1-a5c6-42b7-aa3d-5303c411c3fc/download, HTTP 200, 87 PDF pages,
    sha256 41c41974…cf13. Page numbers below are "PDF page / printed page".
  - C15-N: Norbury et al., "Advances in Space Radiation Physics and Transport", NTRS 20200002751 (preprint PDF fetched,
    see C1; journal identity UNVERIFIED), §3 and §3.1.
- What it provides (verified in C15-D):
  - Source radius: R = coef·A_part^(1/3) + const, with separate constants for 2H, 3H, 3He, 4He (eq. 5.1.7, PDF 37/p.29).
    A_part is the geometric average participant number from projectile and target (eqs. 5.1.2-5.1.6, PDF 36-37/p.28-29;
    r0 = 1.2 fm "from Nagamiya 1981").
  - Group-1 constants (collision-system average mass (A_P + A_T)/2 ≤ 30, which contains 12C + H, C and O), from the
    printed FORTRAN SourceRadius subroutine (Appendix I.2, PDF 67/p.59): coef1 = 0.25, coef3 = 0.25, coef5 = 0.26,
    coef7 = 0.30 (multiplying A_part^(1/3)); additive constants 2.0, 1.6, 1.55, 1.0 for 2H, 3H, 3He, 4He; R in fm. The code
    comment says "group 1 was validated with C-12 C-12 (Lamaire 1979)", and for group 2 it says "not validated because no
    estimates are available".
  - Coalescence radius P0 (MeV/c) from R through the thermodynamic relation (eqs. 5.2.1.1-5.2.1.2, PDF 39/p.31), with
    binding energy, spin and n/p factors. The temperature is set in the code as Tave = 2·EpN/(3k), i.e. kT = (2/3) × the
    LABORATORY beam energy per nucleon (Appendix I.3, PDF 72/p.64). This is an ideal-gas assumption printed only as code.
    No source for using the lab energy is given in the fetched text.
  - Output: a coalescence-radius table only (Appendix I.5-I.6). The model itself gives no yields, no α/p and no
    kinematics or angular prescription. The power law (proton yield to the A-th power) is quoted as the standard
    coalescence relation (sect. 4.4, PDF ~34-40).
- Data the constants were tuned to (C15-D sect. 5.1 and 7, PDF 38/p.30 and PDF 43-52/p.35-44): "The constant are chosen
  such that our coalescence radius estimates are comparable to other analyses estimates for the same system". The
  comparison anchors are coalescence-radius ANALYSES, not cross-section data:
  - Lemaire et al. 1979 (PLB 85B 38): 12C+12C at 800 MeV/u (group 1), 20Ne+NaF at 400 and 800 MeV/u, 20Ne+207Pb at
    800 MeV/u (Tables 3, 4, 8, 9, 10).
  - Mekjian (PRC 17 (1978) 1051): 20Ne+238U at 400 MeV/u (Table 5).
  - Awes et al.: 16O+238U at 315 MeV/u (Table 11).
  - Gutbrod 1976: 20Ne+238U at 400 MeV/u (Table 12).
  - No Dudouet, Divay or De Napoli data (the 2012 dissertation predates them and cites none: grep of the extracted text).
- Stated energy domain: "The source radii do not depend on beam energy. The beam energy per nucleon investigated ranged
  from 100 Mev/nucleon to 4 GeV/nucleon for Ne+NaF and Ne+U" (PDF 43/p.35). The paper claims validity "from tens of MeV
  per nucleon to tens of GeV per nucleon" (C15-P sect. 6). Every comparison is at 315-800 MeV/u; none is at ≤ 100 MeV/u.
- NUCFRG integration (what is verifiable):
  - C15-D sect. 7.3 (PDF 51/p.43): the coalescence radii for 12C+12C, 16O+12C and 12C+64Cu were "used with a simplified
    version of recently released NUCFRG3 in order to estimate the total cross sections". Tables 13-14 (PDF 52-53/p.44-45)
    compare these totals with Lindstrom et al. (LBL fragmentation of 12C and 16O; beam energy of the comparison not
    stated in the table: UNVERIFIED). For 12C+12C the comparisons are 2H 188.9 vs 292 ± 26 mb, 3H 74.7 vs 118 ± 7,
    3He 81.2 vs 135 ± 8 and 4He 99.3 vs 404 ± 36 mb. (These are relativistic-energy LBL data, not project data in any
    role; quoted only to show the source's own validation state.)
  - The dissertation concludes (sect. 8.3, PDF 55/p.47): "Total cross sections estimates do not quite compare with the
    experimental results but needed improvements are unclear due to the lack of sufficient experimental measurements".
  - C15-P states that the radii "will be integrated into the coalescence model in the NUCFRG series … in the near
    future".
  - C15-N §3 and §3.1 state only that NUCFRG3 had corrections for coalescence "(PourArsalan and Townsend, 2013)" and that
    "Further correction to the light ion production channels was provided by integrating a coalescence model developed by
    PourArsalan and Townsend (2013)". It does not say which quantities are set, at which energies it was compared, or
    whether this is in the distributed NUCFRG3 (NIM A 2012, which predates C15-P) or a later NASA-internal version.
  - Neither TP-2018 nor TP-2020 (C2) cites PourArsalan (grep: no hit). The integrated form, its version and its
    validation energies are UNVERIFIED; no further open source was found within the fetch budget.
- Admissibility, re-judged with the dissertation: INADMISSIBLE (R2). Grounds:
  - (1) Missing quantity. The source fixes only a momentum-space coalescence radius P0. Light-ion yields need, in
    addition, a nucleon momentum-space source density, which C15 does not supply. The only integration on record
    (a "simplified" NUCFRG3) is not specified as a reusable prescription; it underestimated the 12C+12C 4He total about
    fourfold by the author's own comparison.
  - (2) Transfer. Even with a nucleon source, attaching a participant-source radius (projectile plus target
    participants) to this exclusive partition needs the uncited choices (a)-(c) of C1.
  - R3: clean (no Dudouet, Divay or De Napoli data; anchors are 1976-1981 Bevalac analyses).
  - Caveats (not grounds): the code gives a definite P0 at 95 MeV/u (kT = (2/3)·E_lab/A; group-1 constants), and the
    source claims validity "from tens of MeV per nucleon". Its single group-1 anchor at 800 MeV/u (Lemaire 1979) and
    the unexplained use of the lab energy in kT make use at 95 MeV/u a declared extrapolation (ruling item 2). No
    kinematic prescription is given; that is an implementation matter.
- Expected D1 effect (information only): a P0 by itself has no D1 effect. Combined with a nucleon source it would move
  model α/p up where the model emits many free nucleons (as C1). The magnitude cannot be stated without the missing
  source density.

### C16. Other models named in this record or in its sources without a row of their own (classification)
| model (where named) | citation (verification) | classification |
|---|---|---|
| Weisskopf-Ewing EMD in NUCFRG3; EMDFRG (C1) | A.M. Adamczyk, J.W. Norbury, Nucl. Tech. 175 (2011) 216-227 (reference list of NTRS 20200002751, fetched) | Electromagnetic dissociation acts at impact parameters without nuclear overlap (NTRS 20200002751 §3.1). It cannot alter the central (0,0) channel, and TP-3533's EMD eqs. (40)-(43) are outside the transcription. Not a candidate (wrong mechanism). |
| Butler-Pearson (1963) and Schwarzschild-Zupančič (1963) coalescence (C4) | Phys. Rev. 129 (1963) 836 and 854 (as cited in PourArsalan 2013, fetched; not separately verified) | The original coalescence form for p-induced reactions at 25-30 GeV; it is the form underlying C1, C2, C4 and C15. INADMISSIBLE under R2: its fitted p0 values are for p + A systems, so it gives no value for 12C + H/C/O (no value for this system), and as an inclusive form it needs the transfer choices (a)-(c) of C1. |
| Mekjian thermodynamic model (C15) | A. Mekjian, PRL 38 (1977) 640; PRC 17 (1978) 1051 (as cited in PourArsalan 2013) | Base of C15. INADMISSIBLE under R2 for the same grounds as C15 (missing nucleon-source density; transfer choices (a)-(c)); its Bevalac-energy anchors are a caveat. |
| Awes et al. and Auble et al. coalescence analyses (C1 reference list) | Awes et al., PLB 87 (1979) 43 (O+U, 20 MeV/u; Crossref verified); Auble et al., PRC 28 (1983) 1552 (16O at 0.8-2.4 GeV; Crossref verified) | System-specific coalescence fits (O+U at 20 MeV/u, central and peripheral; 16O on heavy targets). INADMISSIBLE under R2: they give no value for 12C + H/C/O (the source fixes no magnitude for this system), and as inclusive forms they need the transfer choices (a)-(c) of C1. |
| Sriprisan knockout-ablation-coalescence model, code UBERNSPEC (cited by C15) | S. Sriprisan, PhD dissertation, University of Tennessee, Aug 2008, https://trace.tennessee.edu/utk_graddiss/524 (search-result record only; full text not read) | Per the record abstract: Glauber knockout plus Weisskopf-Ewing ablation plus coalescence extended to α, for nucleon- and nucleus-nucleus spectra. A different formalism (knockout, not TP-3533 geometric abrasion); parameters and fit data UNVERIFIED. INADMISSIBLE under R2 for the same ground as C11-C13 (different formalism: its light-ion content cannot be carried into this exclusive partition without uncited transfer choices). R3 clean by chronology (2008). |
| 3-source / 4-source thermal proton models (C2) | part of Norbury TP-2018/TP-2020 (fetched) | Covered by C2. |
| GEM2 evaporation (C12); Kopylov sampling (C6) | parts of C12 and C6 | Covered by those rows. |
| Goldhaber momentum model; Tripathi σ_R; Rudstam charge dispersion | the current 0047 construction | Not corrections; they are the existing model components. |

## 2. (a) Admissible forms

**None identified on the public record.** Residual: NUCFRG3 (C1) would become a candidate only if its closed-access full
text (NIM A 678 (2012) 21) printed an exclusive, per-channel coalescence prescription that settles the transfer choices
(a)-(c) of row C1, contrary to de Wet's description. This is tested by the non-blocking reference request in row C1.

Under A-8 (g) rule (1) ("form and magnitude fixed by a cited source or by `calibration`-role data"), with R2 applied as
in A-12 (0)(b) and A-12 addendum 1 (4) (the step from source to model value must be in the source), the grounds are:
- Transfer (uncited choices that set the corrected D1): C1, C2, C4, C5, C15, C16 (inclusive or participant-source forms
  carried into this exclusive, Z/A-conserving partition).
- Source disclaims transfer, or gives no value at 95 MeV/u for 12C + H/C/O: C1b, C2 (Θ_C = 110 MeV physically
  inapplicable; thermal parameters fixed at ≈ 1 GeV/n with no energy dependence), C4, C16 (Butler-Pearson, Awes/Auble:
  other systems).
- Missing quantity: C6 (excitation energy), C12 (excitation energy), C14 (no Z = 1 / α/p), C15 (nucleon source
  density).
- Different formalism (outputs or parameters internal to another model): C11, C12, C13, C16 (Sriprisan).
- Not source-authorised (contradicts the source's own prescription): C3.
- Data without a form: C7, C8. Excluded construction: C9. No α/p form: C10.
Energy-domain extrapolation is recorded as a caveat wherever the source's form gives a definite value at 95 MeV/u (C1,
C5, C13, C14, C15), and as a ground only where the source gives no value or disclaims transfer (ruling item 2; A-12
addendum 1 (3) precedent). R3 holds for every candidate: no candidate form was fitted to Dudouet/GANIL 95 MeV/u data or
to reserved data (NUCFRG3 and the Norbury TPs by chronology and reference lists or text; RAADFRG by its stated fit set;
the classical sources by date).

Closest candidates, and what a LATER amendment would need (not for campaign 3):
1. NUCFRG3 coalescence (C1): inadmissible on the public record on the transfer ground. A later amendment would first
   have to freeze and justify the choices (a)-(c) itself (nucleon input, which nucleons coalesce, Z/A-conserving
   exclusive realisation) under its own review; that is a new form, not a transcription of NUCFRG3.
2. Fireball kinematics (C5): cited and parameter-free, but which of this model's nucleons receive fireball kinematics
   is an uncited choice (transfer ground).
Implementation note for such a later amendment (not a ground): a combined change would treat both radius branches
alike (remove the r_P = r_T drop and the C/N discontinuity), give a pre-declared nucleon set a coalescence step and
mid-rapidity kinematics, and leave eq. (35), the peripheral channels, σ_R, K factors and 4He/16O unchanged. It would
then land in the Python reference, rebuild the table (new id) and run B1-R, with fresh blind cases of its own after
campaign 3.

Held-out discriminator to freeze BEFORE any corrected value (for that later amendment):
- D1-type α/p (4He over p, above T_mid, inside the paper's own acceptance) at a different experiment and energy, role
  `evaluation`, acquired and two-reader transcribed before any model value. Candidates: De Napoli 2012 (12C + C,
  62 MeV/u, LNS) or FAZIA arXiv:2609.03636 (12C + C, 62 MeV/u, 2°-8°, CC BY 4.0) for the equal-radius branch; Divay 2017
  (12C + O and + C, 50 MeV/u, GANIL) for the r_P < r_T branch, labelled "same-technique". Graded once with the A-14 d-rule
  and threshold form (u_rel + 0.25).
- A participant-kinematics discriminator: IMP 80.5 MeV/u 12C + C light-particle yields at 30°/60°/120°
  (arXiv:2106.00983), or the large-angle Divay data (role `evaluation`).
- A table-only DEFECT gate (not a trigger): |α/p(12C+N)/α/p(12C+C) - 1| below a pre-set bound at 94.6 and
  150-400 MeV/u (removes the r_P = r_T step).
- O2218 and the reserved O2170 subentries stay reserved for 0048 library arms (A-14 (8); 0048 §2.2).

## 3. (b) Per-candidate inadmissibility reasons (phrasing for the A-15 record; search date 2026-12-22)
- C1 NUCFRG3 (Adamczyk et al., NIM A 678 (2012) 21, DOI 10.1016/j.nima.2012.02.021): inadmissible on the public record
  (R2).
  - The printed p0 values are not verified (closed access); the inadmissibility does not rest on them.
  - Its coalescence is inclusive and averaged over impact parameter (de Wet 2017, p. 9). Applying it to the exclusive
    event partitions of this model needs three choices the source does not make: the nucleon-yield input, which
    channels' nucleons coalesce, and the Z/A-conserving exclusive realisation.
  - Each choice sets the corrected D1 value, so the corrected value would not be fixed by the cited source (R2 as
    applied in A-12 (0)(b) and A-12 addendum 1 (4)).
  - R3 is satisfied (it predates all Dudouet, Divay and De Napoli data).
  - Residual: only an exclusive, per-channel prescription in the full text would remove this ground (non-blocking
    reference request, row C1 items (a)-(g)).
  - Caveat, not a ground: energy domain unverified.
- C1b RAADFRG coalescence (de Wet 2017): inadmissible (R2). The source disclaims transfer: its coalescence radius is
  fitted inside RAADFRG's own formalism (Olson et al. data, 290-2100 MeV/u), stated by the author to be
  formalism-specific and untested below 100 MeV/u. R3 is satisfied.
- C2a/C2b Norbury NASA/TP-2018-220077 and NASA/TP-2020-5001740: inadmissible (R2).
  - No definite value at 95 MeV/u: the thermal-source parameters were fixed at 0.8-1.05 GeV/n with no energy
    dependence, and the fireball temperature Θ_C = 110 MeV is physically inapplicable at 95 MeV/u (it exceeds the
    ≈ 23 MeV per nucleon of available c.m. kinetic energy).
  - Transfer: as inclusive DDCS models they need the uncited choices of C1.
  - R3 is satisfied.
- C3 TP-3533 eqs. (33)-(37) on the ΔA ≥ A_P - 0.5 cells: inadmissible (R2). The source explicitly prescribes eqs.
  (38)-(39) (single nucleons) or omission for these cells, so the extension is not source-authorised (A-12 (0)(b)
  precedent).
- C4 Gutbrod 1976 / Nagamiya 1981 coalescence parameters: inadmissible (R2). The source disclaims transfer: the
  composite-to-proton ratio "strongly depends on the projectile and target masses and the beam energy", so the values
  measured at 250-2100 MeV/u fix none for 12C + H/C/O at 95 MeV/u. The inclusive form would also need the transfer
  choices of C1.
- C5 Westfall 1976 / Gosset 1977 fireball: inadmissible (R2, transfer). The fireball is the combined projectile and
  target participant set. Which of this model's nucleons receive fireball kinematics, and how target participants
  (not booked by this model) enter, are choices the source does not make, and they set the windowed D1. Caveat: use
  below the tested ≥ 250 MeV/u is an extrapolation of a parameter-free form.
- C6 Fermi break-up / SMM: inadmissible (R2, missing quantity). The channel mix is set by an excitation energy that
  neither the source nor TP-3533/0047 §4 supplies for the disintegrating system, so any value would be uncited. The
  Geant4 implementation is also excluded for the default table and arm A (0047 l.137-138; 0048 §2.7).
- C7 De Napoli 2012; FAZIA arXiv:2609.03636; IMP arXiv:2106.00983, and C8 Divay 2017: these are data, not forms. With
  no admissible form to calibrate, a calibration-role use would require an uncited new form (R2). Divay additionally
  shares the technique that fired H1. They are reserved as prospective `evaluation` discriminators for a later
  correction.
- C11 QMSFRG (Cucinotta et al. 1998/2007), C12 CEM03.03/LAQGSM03.03 (Mashnik et al. 2008) and C13 ABRABLA/ABLA07
  (Gaimard-Schmidt 1991; Kelić et al. 2008): inadmissible (R2, different formalism / transfer).
  - Each light-ion content follows from that model's own nucleon phase space or excitation-energy prescription.
    Carrying it into this TP-3533-based exclusive partition needs choices the sources do not make (C12 additionally
    lacks the excitation energy, as C6).
  - Taking their outputs as tables is the library-arm route (decision 0048), not a cited correction.
  - R3 is satisfied by chronology for the published versions.
  - Caveats: the C11 light-ion parameters are unverified; C13 is validated on relativistic heavy residues.
- C14 Sihver 1993 / EPAX (Sümmerer-Blank 2000): inadmissible (R2, missing quantity). They give σ_R and heavy-fragment
  partials (Z_F ≥ 2), with no proton yield and no α/p.
- C15 PourArsalan-Townsend thermodynamic coalescence (PhD dissertation, University of Tennessee, 2012; J. Phys. Conf.
  Ser. 420 (2013) 012063, DOI 10.1088/1742-6596/420/1/012063; both read in full 2026-12-22): inadmissible (R2).
  - Missing quantity: it supplies only a coalescence radius P0 (group-1 constants 0.25/0.25/0.26/0.30 fm plus
    2.0/1.6/1.55/1.0 fm, dissertation App. I.2), with no nucleon source density and hence no yields.
  - Transfer: attaching a participant-source radius to this exclusive partition needs the uncited choices of C1.
  - R3 is satisfied.
  - Caveats: the single 800 MeV/u group-1 anchor (Lemaire 1979) and the unexplained kT = (2/3)·E_lab/A. Its only
    recorded NUCFRG3 integration underestimated the 12C+12C 4He total about fourfold (author's comparison), and the
    later NASA integration is unspecified (NTRS 20200002751; UNVERIFIED).
- C16 other named components: inadmissible (R2) or not candidates.
  - Weisskopf-Ewing EMD: wrong mechanism (non-overlapping impact parameters).
  - Butler-Pearson / Schwarzschild-Zupančič: p + A values, no value for this system; inclusive transfer.
  - Mekjian: grounds as C15.
  - Awes/Auble: system-specific fits giving no value for 12C + H/C/O; inclusive transfer.
  - Sriprisan knockout-ablation-coalescence: different formalism.
- C9 Geant4 QMD/BIC/INCL: excluded as construction for the default table and arm A (0047 l.137-138; 0048 §2.7), and
  circular with the TOPAS acceptance target.
- C10 Toshito 2007, O1044: calibration role but no α/p content. Zeitlin 2007/2011: consumed evaluation (R4).
  Dudouet 2014/O2218: reserved and the same experiment family as the fired data (R3/R4). Haettner 2013, Matsufuji
  2003/2005, Gunzert-Marx 2008: thick-target yields that need transport and provide no form. Rovituso 2017: 4He
  projectile. Toppi 2016: Au target.
- Ground statement for the A-14 (4) record (ruling wording): no cited source or `calibration`-role data fixes a
  correction of the 12C α/p split as it would act in this exclusive event model at 95 MeV/u. Every cited light-ion
  form is inclusive, or needs an excitation energy, a participant mapping or a nucleon-source density that the source
  does not supply. Energy-domain extrapolation is recorded as a caveat where the source fixes a value, and as a ground
  only where the source gives no value or disclaims transfer (A-12 addendum 1 (3) precedent).
  - Context only, not a ground: keeping the A-13 pre-registered B/K comparison interpretable. This must not be argued
    as "the library replaces the sampler" (decision 0048 keeps the analytic sampler as default and arm A, 0048 l.54,
    l.296), nor as schedule.

## 4. Licensing and provenance notes
- Nothing was copied into the repository. NASA TPs: US-government works (public-domain status UNVERIFIED); cited only.
  de Wet dissertation: institutional repository, licence UNVERIFIED; cited only. arXiv:2609.03636 is CC BY 4.0, and
  arXiv:2106.00983 carries the arXiv non-exclusive licence: metadata only, values not viewed. EXFOR O2170/O2218 were not
  opened.
- Exposure disclosure: the C7/C8 candidate data sets were NOT viewed numerically, so they remain usable as held-out
  `evaluation` data.
