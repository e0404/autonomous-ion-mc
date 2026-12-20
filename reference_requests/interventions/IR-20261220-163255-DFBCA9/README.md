# Human Intervention Request IR-20261220-163255-DFBCA9

**Task:** V3-009
**Category:** external-data
**Status:** open

## Summary

V3-009 B2 close-out: energy-resolved light-fragment spectra (Dudouet 2013/2014, 12C on C/H/O/Ti/PMMA at 95 MeV/u) exist only behind the login of hadrontherapy-data.in2p3.fr; the agent has no credentials. H1 and H2 (secondary Z = 1/2 energy spectra) are UNDETERMINED without them, and by the frozen A-11 (6) joint rule the H5 correction (fragment-proton nuclear attenuation, FIRED for C/He/O) is deferred. Not a clinical claim.

## Why autonomous resolution is not possible

Charter category 3 (physical or externally held data). The committed transcriptions S1 (Dudouet et al. PRC 88 (2013) 024606) and S2 (PRC 89 (2014) 064615) contain only energy-integrated angle-integrated and angular cross sections. The energy-resolved, isotope-resolved spectra needed to apply the frozen KE/u > T_mid cut on the data side (A-11 D1/D2) are published as figures and as data files on hadrontherapy-data.in2p3.fr, which requires an account the acquisition tool cannot create or use (no credentials, no private URLs); EXFOR raw entries return HTTP 402 to this client. Plan lines 1054-1060 (A-11, review correction 2) defer the decision whether to ask for operator-side access to the B2 close-out after D5, which is now reached (b2/triggers.json: H1/H2 UNDETERMINED, H3/H4/H5 FIRED). A-11 (6) also requires the operator to be informed when H5 FIRED with H2 NOT_EVALUABLE: the H5 correction is deferred (no one-sided Z = 1 change); recorded as A-12 addendum 1 (commit f9238465) and decision 0047 limitations 24-25. This request asks for data access only; no scientific decision is delegated. Not a clinical claim.

## Exact requested input or action

Please answer one of: (A) you can provide the energy-resolved Dudouet 2013/2014 fragment spectra (e.g. the hadrontherapy-data.in2p3.fr data files, or supplementary material) as files placed where the acquisition tool can read them, together with their provenance (URL, download date); the agent will then acquire them in role `evaluation`, prospectively amend the plan (fresh evaluation of D1/D2 only on the new data, no re-grading of consumed data), and the H2/H5 joint rule of A-11 (6) decides the H5 disposition; (B) access is not available or not wanted: H1 and H2 stay UNDETERMINED, the H5 correction stays deferred, and this is recorded as a final limitation of V3-009; (C) other instruction. If no response arrives, the agent proceeds under (B) and continues the remaining B2 close-out work (information-only replication record, final report) in the meantime. Not a clinical claim.

## Decision or task depending on this request

Not specified.
