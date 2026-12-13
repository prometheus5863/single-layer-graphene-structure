# I10 — FORGE 2026-12-13: the contact doping tail sets the density-dependent Fabry–Pérot cavity of a ballistic graphene Josephson junction

New candidate. The seed list S1–S4 is used up (I5–I8). This candidate reuses the Kwant BdG builder of I5 (killed 2026-12-12; its builder and validations stay reusable) and the src W-rule contact level. It moves from a single NS interface to the S–graphene–S junction, which is the device class of the registered title (TBG–SC junctions). It also gives a second data test of the contact tail that killed I1 on magnitude.

**Candidate claim (to be tested):** in edge- or top-contacted ballistic graphene JJs, the superconductor n-dopes the graphene next to it. When the channel is p-doped, the pn junctions form a Fabry–Pérot (FP) cavity, and this cavity modulates both R_n and I_c. Ben Shalom et al. 2016 infer that the cavity length L* varies with gate voltage, dropping to about L/2 at low hole doping. They describe this phenomenologically only, with no microscopic profile. For a contact tail n(x) = n_g + (n_c − n_g)·f(x), the pn junction sits where n(x) = 0. With the src tail f = 1/(1 + x/λ), this gives x_pn = λ·n_c/|n_g|, so

  **L*(n_g) = L − 2 λ n_c / |n_g|**  (p branch; |n_g| ≫ n*)

This is a one-parameter law, set by the product λ·n_c. With n_c taken from the src W-rule (no fit), λ is the only unknown. It must be the same for every device length L and every gate voltage. That makes the law falsifiable on the digitised L*(ΔV_g) of Ben Shalom Fig. S3a, and on Calado's L_FP/L = 1.3/1.5 and 0.8/1.0 µm. The same profile in Kwant then predicts the FP phase and visibility of I_c(n_g) and the p/n I_cR_n asymmetry.

Back-of-envelope (not a run; to be redone as experiment 1):
- I5's src W-rule level for Nb is ΔE_F = +0.46 eV, so n_c = (ΔE_F/ħv)²/π ≈ 1.55×10¹³ cm⁻².
- Ben Shalom: L* ≈ L/2 at low hole doping for L = 0.3 µm. Taking |n_g| ≈ 5×10¹¹ cm⁻² (an assumed value, to be read off the figure) gives λ ≈ 0.075 µm × |n_g|/n_c ≈ 2.4 nm.
- That is the same order as the λ ≈ 5 nm that I1 took from Malec's peak position (12-04), and far below Echtermeyer's 100–200 nm. If the digitised data confirm it, two independent datasets (dc R_c and a SC cavity) would pick the same short tail.

## Stage 1 — Prior art

Searches (4, all standard):
- "ballistic graphene Josephson junction Fabry-Perot oscillations critical current p-n contact doping MoRe edge-contacted"
- "tight-binding simulation graphene Josephson junction contact doping profile critical current Fabry-Perot arXiv"
- "graphene SNS junction IcRn asymmetry electron hole branch contact-induced pn junction superconducting contacts theory"
- "Fabry-Perot graphene contact-induced pn junction effective cavity length density dependent position of pn junction supercurrent oscillations period"

Pages fetched (2, both OK):
- ar5iv arXiv:1501.06817 (stored copy, text, no figures)
- arXiv:1504.03286 PDF (stored copy, text, no figures)

Rows marked *snippet only* must be read before any novelty claim.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Calado et al., Nat. Nano. 10, 761 (2015), [arXiv:1501.06817](https://arxiv.org/abs/1501.06817), doi:10.1038/nnano.2015.156 (fetched) | MoRe edge-contacted hBN/G/hBN JJs; I_c FP oscillations on the p side only; tight-binding with a 100 nm fixed-μ region at each lead, a tanh[(x−x0)/25 nm] n→p step, a = 2 nm, and 60 % contact transparency | L_FP = 1.3 µm vs L = 1.5 µm, 0.8 vs 1.0 µm; explained by back-gate screening plus ~100 nm n-regions; I_c > 100 nA at 30 V; J up to ~200 nA/µm | n-region length and doping are **hand-set**, with no value stated; L_FP is a single constant per device, not a function of n | ancillary tight-binding code (arXiv); two (L, L_FP) data pairs; Fig. 3b G_N and I_c vs V_g for digitising |
| Ben Shalom et al., Nat. Phys. 12, 318 (2016), [arXiv:1504.03286](https://arxiv.org/abs/1504.03286), doi:10.1038/nphys3592 (fetched) | Nb-contacted encapsulated JJs, W = 0.5–8 µm, L = 0.15–2.5 µm (> 20 devices); FP in R_n and I_c | "the position of pn junctions varies with Vg"; inferred L* drops by up to ~2× at low hole doping (Supp. Fig. S3a); I_cR_n ≈ 0.3–0.4 of 2.07Δ/e; electron side somewhat larger | L* is inferred, **not modelled**; no doping value for Nb (only a "few V" NP shift); the authors say no ballistic Josephson theory gives the coefficient | **Fig. S3a L*(ΔV_g)** is the primary digitising target; C_g ≈ 5×10¹⁰ cm⁻²/V; Fig. 2c I_cR_n |
| Allen et al., Nat. Phys. 12, 128 (2016), [arXiv:1506.06734](https://arxiv.org/abs/1506.06734) (*snippet only*) | suspended Ti/Al graphene JJ; Fraunhofer imaging of FP cavity modes | Ti/Al n-dopes the contact (n–n or n–p junction near the interface) | real-space mode structure, not L*(n) | third SC (Al) and a cross-check of the n-doping sign |
| Nanda et al., Nano Lett. 17, 3396 (2017), [arXiv:1612.06895](https://arxiv.org/abs/1612.06895) (*snippet only*) | CPR of MoRe graphene JJs in a SQUID; tight-binding "with realistic graphene-superconductor interfaces" | CPR skewness oscillates in antiphase with FP resistance; qualitative agreement | qualitative only; interface model to be checked | CPR skewness as a later observable |
| Rakyta, Kormányos & Cserti, PRB 93, 224510 (2016), [arXiv:1512.03303](https://arxiv.org/abs/1512.03303) (*snippet only*) | efficient tight-binding Josephson-current method; long ballistic SGS | qualitative match to Ben Shalom's I_c(L) | doping profile treatment unknown (read) | the method (Green's-function I_c), if Kwant's is too slow |
| arXiv:2603.01269 (2026), "Sub-Sharvin conductance and Josephson effect in graphene" (*snippet only*) | Dirac-BdG S-g-S with a longitudinal potential profile tuned from rectangular to parabolic | unipolar: I_cR_n moves from 2.1–2.4; tripolar (μ < 0): G_N and I_c suppressed, I_cR_n stays near the graphene range | gate-electrode profiles, not a metal-work-function contact tail; no data comparison seen in the snippet | the tripolar I_cR_n result is a direct check for our p branch; **closest theory threat; read in full on day 1** |
| Titov & Beenakker, PRB 74, 041401(R) (2006), [cond-mat/0605564](https://arxiv.org/abs/cond-mat/0605564) (*snippet only*) | Dirac-BdG I_c of undoped short ballistic graphene | I_c ≈ (W/L)eΔ0/ħ; I_cR_n ≈ 2.07Δ/e at the Dirac point | ideal leads, no contact tail | exact-limit validation |
| arXiv:2310.12040 (parallel ballistic graphene JJs) and arXiv:2607.11721 (moiré Hofstadter Josephson) (*snippets only*) | MoRe JJs; FP cavity length from L = m√π/√n, constant L | treat the cavity as fixed-length | same gap: no L*(n) law | extra (n, m) FP-maximum datasets for digitising |

**Wedge:** the closest work either hand-sets the contact n-region (Calado) or infers L*(V_g) with no model (Ben Shalom). No paper found derives L*(n_g) from a per-metal contact doping level with a single tail length, nor tests it across device lengths. The risk is that 2603.01269 or a normal-state FP paper (Rickhaus 2013, Grushina 2013; not read today) already gives the closed form. Day 1 must read 2603.01269 in full, plus one targeted search on "cavity length" + "pn junction position" + "gate voltage". If the closed form plus a no-refit test across lengths is already published, the idea is KILLED (prior art).

## Stage 2 — Mechanisms (levers that decide the outcome)

1. **Contact level n_c (per SC).** From the src W-rule: Nb, Mo and Re all sit below W0 = 5.4 eV, so the sign is n-type, as observed by Calado, Ben Shalom and Allen. The magnitude (≈ 10¹³ cm⁻²) sets λ·n_c. Note that the src rule was calibrated on top contacts; these devices are edge-contacted.
2. **Tail shape f(x).** The src 1/(1 + x/λ) gives L* = L − 2λn_c/|n_g|. An exponential tail gives L − 2λ ln(n_c/|n_g|), and back-gate screening near a metal edge gives a different law again. The functional form of L*(n_g) discriminates between them before any magnitude test.
3. **pn sharpness vs λ_F.** A sharp junction transmits at wide angles and a smooth one Klein-filters. This sets the FP visibility, and hence the I_c oscillation amplitude, but not the period.
4. **Contact transparency.** Calado needs 60 %. In our model this enters as the Andreev/normal interface barrier. It multiplies I_c, so it must be fixed once, from the n branch where there is no cavity.
5. **Short vs long junction (L vs ξ).** Short-junction FP is in G_N ↔ I_c lock-step. Long-junction FP (Ben Shalom L up to 2.5 µm) shifts the phase. This decides whether I_c(n) or only L*(n) can be compared.

## Stage 3 — Options

- **Ambitious:** a Kwant S–G–S junction on the src W-rule profile (n_c per SC, one λ) giving R_n(n_g), I_c(n_g) and I_cR_n(n_g) with no per-device fit. Compare it with Ben Shalom (Nb, several L), Calado (MoRe) and Allen (Ti/Al). Then swap the channel for TBG (I9's v*(θ)) to predict the FP period vs twist, which is the registered-title extension.
- **MVP (≤ 7 EXECUTE days):**
  1. Closed-form L*(n_g) for the src tail plus two alternative tails.
  2. Digitise Ben Shalom Fig. S3a L*(ΔV_g) (several L if shown) and Calado's two (L, L_FP) pairs.
  3. Fit the one parameter λ per device and test whether it is the same across L. Then check one Kwant normal-state FP run (G_N(k_F) on the profile) against the closed form.
  This needs no I_c calculation, so it is cheap. I_c comes second.

## Stage 4 — Decision block

| Pick | 7-day test | Success metric | Kill condition | Risks | First experiment |
|---|---|---|---|---|---|
| MVP: closed-form + Kwant-normal-state L*(n_g) on the src contact tail vs digitised Ben Shalom Fig. S3a and Calado L_FP | the one-parameter law L* = L − 2λn_c/\|n_g\| (n_c from src W-rule for Nb/MoRe) fits the digitised L*(ΔV_g) for each device with **one λ shared across device lengths** | (a) RMS of L*/L ≤ 0.1 with one shared λ for ≥ 2 Nb devices of different L; (b) the shared λ lies within 2× of I1's Malec-picked 5 nm *or* the src default, stated before the fit; (c) the src tail's functional form beats the exponential and constant-shift alternatives on AIC | (1) prior art already gives L*(n) from a contact-doping tail with a cross-length test (KILLED, prior art); (2) the per-device λ differs by > 3× across L, or a constant-shift L* = L − δ fits as well (AIC Δ < 2), so the tail law is not testable; (3) Fig. S3a is not digitisable and no other L*(n) dataset is found within 3 EXECUTE days | edge-contact geometry vs the src top-contact calibration; back-gate screening could dominate the tail (a different lever, not ours); the ΔV_g → n_g conversion (C_g ≈ 5×10¹⁰ cm⁻²/V, from the paper) may differ per device; the Nb W-rule n_c may be far off (I1 found magnitude misses) | read arXiv:2603.01269 in full and run one targeted search (prior-art kill check); then `run_fp_cavity_law.py`: L*(n_g) for the src 1/(1+x/λ), exponential and screened tails at n_c(Nb) and n_c(MoRe), using src `contact_edge_carrier_density` and `doping_profile` (imported, unchanged). **Validation:** n_c → 0 gives L* = L exactly, and Kwant normal-state G_N(k_F) maxima of a uniform cavity sit at k_F L = mπ (spacing Δk = π/L to < 1 %) |

**Day budget:** MVP 7 EXECUTE days. I5 was killed on 12-12, so this joins I9 as the second live idea; nothing was parked.
