# I13 — FORGE 2026-12-28: does I12's derived-contact-profile chain carry over to Bernal bilayer graphene JJs, where anti-Klein tunnelling should make the hole-side supercurrent suppression much stronger and qualitatively different?

**Origin.** Monday FORGE, by the < 2 LIVE rule: I12 became PAPER-READY on 12-26 and is no longer LIVE, so only I9 (new, 0 days) was LIVE. No run happened on Sunday 12-27, so there was no Sunday forge. The seed list S1–S4 is used up, so one candidate was forged, not two. It is built on the one chain in this repo that has met its metrics, I11 electrostatics → I12 short-junction I_c. It changes only the normal-region Hamiltonian. That same step is needed for the registered title (TBG–SC junctions): a 4-band bilayer is the strongly coupled limit of a twisted bilayer, and large-angle TBG is the decoupled limit (I9's v*(θ)).

**Question.** Monolayer pn junctions are Klein-transparent at normal incidence. Bernal-bilayer (BLG) pn junctions are anti-Klein: at a sharp step, normal incidence is fully reflected (Katsnelson 2006). BLG also has a constant density of states, so its quantum capacitance and screening differ from the monolayer's. With a metal-contact profile derived from the same electrostatics (BLG DOS in place of the monolayer's) and nothing fitted to supercurrent data, does the model predict the BLG hole/electron I_c ratio and hole-side FP period? Is the BLG ratio predicted to be far below the monolayer's 0.2–0.3?

## Stage 1 — Prior art

Searches (4, all standard):
- "twisted bilayer graphene Josephson junction large twist angle critical current gate dependence superconducting contacts MoRe Nb electron hole asymmetry"
- "bilayer graphene Josephson junction ballistic Fabry-Perot critical current hole side contact doping pn junction arXiv"
- "twisted bilayer graphene p-n junction transmission renormalized Fermi velocity Klein tunneling theory twist angle"
- "bilayer graphene Josephson junction critical current suppressed hole side npn chiral tunneling anti-Klein superconducting contacts experiment"

Pages fetched (2, both OK): arXiv:2412.10640v3 html (Sharma 2024), and the KIT thesis of R. Du (2015), of which the first 100 kB of 217 kB was read. Rows marked *snippet only* must be read before a novelty claim.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Katsnelson, Novoselov & Geim, Nat. Phys. 2, 620 (2006), [doi:10.1038/nphys384](https://doi.org/10.1038/nphys384) | chiral tunnelling through a sharp barrier, monolayer vs bilayer | BLG: perfect **reflection** at normal incidence (anti-Klein) | sharp step only; no superconductivity, no contact profile | **the exact validation limit** (sharp BLG step, k_y = 0 → T = 0) |
| R. Du, PhD thesis, KIT (2015), [KIT repository](https://publikationen.bibliothek.kit.edu/1000051047/3769290) (fetched, first 46 %) | hBN/BLG/hBN with Ti/Al edge contacts (L ≈ 1 µm and 0.8 µm, W/L 5), back gate 317 nm SiO2 + 150 nm local top gate; FP fringes; supercurrent; anti-Klein → Klein crossover near the band edges | I_cR_n = 0.72 Δ/e at 2.23×10¹² cm⁻²; metal-overlapped region n-doped, n⁰_M = 1.47×10¹² cm⁻² **set from measured CNP peaks** with a parallel-plate model (§3.3.1) | contact doping hand-set from data, not derived; whether the Ch. 4 supercurrent (Figs. 4.13 bipolar supercurrent, 4.18 I_cR_n vs V_bg, V_tg) uses a contact-profile transmission model was not visible | **data candidate**: both-polarity I_c / I_cR_n on a known-L BLG JJ; their measured n⁰_M is an independent check on the derived contact level |
| Sharma et al. 2024, [arXiv:2412.10640](https://arxiv.org/abs/2412.10640) (fetched) | hBN/BLG JJs with MoRe contacts, L 400–700 nm, W 4 µm, 323 nm SiO2 back gate, 1.37 K | δE = ħv_F/2π(L + ξ) tracks the BLG Fermi velocity, so δE depends on density (unlike monolayer); Δ 0.99 meV | **electron side only** (V_G 8–21 V); no contact doping, pn or hole-side FP | the BLG v_F(n) Thouless form (long-junction check); MoRe level already pre-declared in I12 (4.722 eV) |
| Allen et al., Nat. Phys. 12, 128 (2016), [arXiv:1506.06734](https://arxiv.org/abs/1506.06734) (*snippet only*) | suspended BLG JJ, Fraunhofer imaging of the supercurrent density | FP cavity modes imaged; I_c oscillates with FP period | suspended, contact-doped cavity not modelled | possible second dataset (geometry differs: suspended, no gate dielectric screening) |
| Zare Rameshti, Zareyan & Moghaddam 2015, [arXiv:1503.05794](https://arxiv.org/abs/1503.05794) (*snippet only*) | theory: BLG flake JJ contacted through monolayer sheets on different layers | π–0 transitions vs doping/bias | layer-selective contacts, no pn contact doping, no data | none directly; a BLG BdG reference |
| Bahlaoui & Zahidi 2025, [arXiv:2502.16183](https://arxiv.org/abs/2502.16183) (*snippet only*) | Klein tunnelling and FP resonances through a rectangular barrier in TBG (low-energy model) | anisotropic transmission vs chirality | rectangular gate barrier; no superconductivity, no contact | the TBG extension's transmission check |
| Nature Commun. 2024, [doi:10.1038/s41467-024-44952-6](https://doi.org/10.1038/s41467-024-44952-6) (*snippet only*) | WSe2/BLG/WSe2 dual-gated JJ, NbTiN | I_c minimum in the inverted-gap phase (helical edge modes) | displacement-field physics, not contact pn | warns that a back-gate-only sweep also changes the layer asymmetry (gap) |

**Wedge.** In the works found, the BLG contact doping is either hand-set from CNP peaks (Du) or absent (Sharma, Allen), and anti-Klein transmission is computed only for sharp or gate-defined rectangular barriers. No one derives the BLG metal-contact profile from electrostatics, feeds it into a 4-band transmission → short/long-junction I_c, and predicts the hole/electron I_c ratio of a measured BLG JJ with no refit. **Not killed.** Owed before any novelty claim: the remaining 54 % of Du's thesis (Ch. 4 supercurrent model); the published version of Du's anti-Klein work (not located); a targeted search for 'bilayer graphene Josephson contact doping transmission theory'.

## Stage 2 — Mechanisms (levers that decide the outcome)

1. **Anti-Klein vs Klein filtering at the contact pn junctions.** A sharp BLG pn junction reflects normal incidence, while a smooth one (width ≫ λ_F) passes an evanescent-tunnelling window whose width is set by the gradient (BLG analogue of Cheianov–Fal'ko). The derived profile's width decides which regime holds. This is the main lever for the p/n I_c ratio.
2. **Constant BLG DOS → different screening.** The quantum capacitance is constant (m*/πħ²), not ∝ √n. The contact tail and the cavity length L*(n) change shape, so the FP period of the hole-side I_c changes too.
3. **Gap opened by the back-gate field.** Back-gating alone sets a layer asymmetry U(n) (McCann & Koshino, Rep. Prog. Phys. 76, 056503 (2013), [doi:10.1088/0034-4885/76/5/056503](https://doi.org/10.1088/0034-4885/76/5/056503)). Near the contact the asymmetry is large, which shifts the transmission and can make the pn region insulating at low n.
4. **Evanescent and trigonal-warping channels.** Near the CNP the modes that carry current are evanescent. Trigonal warping (γ3) matters below ~10¹¹ cm⁻². The MVP keeps the γ0/γ1 4-band model and checks γ3 only as a sensitivity.
5. **Short vs long junction.** Du's devices are L ≈ 0.8–1 µm with Al (ξ long), so they are near-long. I12's short-junction Beenakker sum gives ratios. Magnitudes need Sharma's δE form or a Kwant BdG check.

## Stage 3 — Options

- **Ambitious:** one paper on the three regimes of a bilayer. Monolayer (I12, done), Bernal BLG (this), and large-angle TBG (two Dirac cones with v*(θ), I9), all through the same electrostatics → transmission → I_c chain, with contact levels from the same W-rule. Data: Ben Shalom/Amet (ML), Du (BLG), and Rui 2020 (Al–TBG 12°).
- **MVP (≤ 7 EXECUTE days):** (i) swap the I11 TF-Poisson solver's DOS for the BLG constant DOS. A new file in `research/I13-…/` imports the I11 solver unchanged if it accepts a DOS function, and otherwise copies it with attribution. (ii) 4-band (γ0, γ1) transfer matrix through the solved φ(x) at fixed k_y. (iii) Short-junction I_c and R_N vs n_g, plus the p/n ratio and the hole-side FP period. (iv) Locate and digitise one both-polarity BLG I_c(V_g) or I_cR_n(V_g) dataset with known L (Du thesis Fig. 4.13/4.18 first). Null models: the I12 monolayer chain at the same contact level (does chirality matter?), and an abrupt BLG step at the same n_c.

## Stage 4 — Decision block

| | |
|---|---|
| **Pick** | MVP: derived-profile BLG chain, short-junction ratio, one both-polarity BLG dataset, no refit |
| **7-day test** | predicted BLG I_c(−\|n\|)/I_c(+\|n\|) and hole-side FP period vs one digitised BLG dataset; plus the prediction-only contrast BLG vs ML ratio at the same contact level |
| **Success metric** | (a) with the contact level from the src W-rule (Ti/Al → Ti level, or Al; pre-declared before the data are read), the p/n I_c ratio is within 30 % of the data at ≥ 4 of 6 densities; (b) hole-side I_c FP period within 15 %; (c) beats both nulls (ML chain, abrupt BLG step) on RMS log ratio |
| **Kill condition** | (1) prior art computes BLG JJ I_c(n) on a derived contact profile and compares it with data; (2) with no refit the p/n ratio is off by > 2× at ≥ 4 of 6 densities; (3) no digitisable both-polarity BLG I_c(n) or I_cR_n(n) for a known-L device within 3 EXECUTE days |
| **Risks** | data may not exist in digitisable form (Du's thesis is the only lead; Sharma is electron-only); Ti/Al contact level is a Ti question (I3: chemisorbed, W-rule unreliable) → pre-declare and report both Ti and Al; back-gate-induced gap needs a self-consistent layer asymmetry (MVP: Hartree two-layer estimate, flagged); L ≈ 1 µm with Al is near-long, so only ratios are trusted |
| **First experiment** | `run_blg_pn_transmission.py`: 4-band BLG transfer matrix through a potential profile φ(x) at fixed k_y and E. **Validation:** sharp symmetric step (electron → hole at equal \|E\|), k_y = 0 → T = 0 to < 1e-8 (Katsnelson 2006 anti-Klein). Then the BLG-DOS TF-Poisson profile on Du's geometry (317 nm SiO2, L 1 µm) at the pre-declared contact level |

**Scheduling.** Live after this forge: I9 (new, 0 days) and I13 (new, 0 days). Both build toward the title, and I13 starts from validated, committed code. The next EXECUTE day (12-29) goes to I13 day 1, because its first step reuses the I11/I12 chain directly and has an exact validation. I9 (`run_bm_vstar_window.py`) stays the standing alternative.
