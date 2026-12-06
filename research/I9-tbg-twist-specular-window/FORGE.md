# I9 — FORGE 2026-12-06: twist angle as the knob that opens the specular-Andreev window in TBG–superconductor junctions

New candidate. The seed list S1–S4 was used up on 11-22 and 11-29, so this candidate extends S3/I5 into the registered title (quantum transport in TBG–superconductor junctions).

**Candidate claim (to be tested):** specular (interband) Andreev reflection needs |E_F| < Δ over the junction. In monolayer and Bernal-bilayer graphene, charge puddles set an energy floor δE = ħv√(πn*/g). For hBN-encapsulated samples (n* ≈ 10¹⁰ cm⁻²) this floor is ≈ 8–12 meV, far above Δ ≈ 1–1.5 meV, so specular AR survives only in exceptional vdW samples (Efetov 2016). In TBG away from the magic angle, the low-energy bands are still Dirac cones, but their velocity is renormalised (v*/v0 = (1−3α²)/(1+6α²), α = w/(ħv0kθ); Bistritzer & MacDonald 2011). So at the same n*, δE(θ) ∝ v*(θ) falls with θ. **Prediction:** there is a twist window, above the flat-band regime and below the angle where δE > Δ, in which a deposited superconductor can show specular AR. The paper result is where that window lies for Nb/MoRe/Al/NbSe2, with I1/I2 contact doping on the normal side. A second observable on the same lever is the ballistic Thouless energy δE_T = ħv*/(2π(L+ξ)). It sets the I_c(T) decay, which Sharma et al. 2024 used to extract v_F in BLG.

Back-of-envelope (BM continuum, w = 110 meV, v0 = 10⁶ m/s, n* = 10¹⁰ cm⁻², g = 8; not yet a computation, to be redone as experiment 1):

| θ (°) | v*/v0 | δE_puddle (meV) | crude E_vHs ≈ ħv0kθ/2 − w (meV) |
|---|---|---|---|
| 1.2 | 0.15 | 1.2 | ~7 |
| 1.5 | 0.31 | 2.6 | ~37 |
| 2 | 0.52 | 4.3 | ~86 |
| 3 | 0.74 | 6.1 | ~180 |
| 12 | 0.98 | 8.1 | ~1060 |

For these numbers, δE < Δ_Nb ≈ 1.5 meV only near θ ≈ 1.2–1.3°, where E_vHs is still several Δ. That makes a **narrow, falsifiable window**. If the proper calculation closes the window, the idea dies cleanly (see the kill condition).

## Stage 1 — Prior art

Searches (4): "specular Andreev reflection twisted bilayer graphene Fermi velocity renormalization superconductor junction" (standard); "twisted bilayer graphene Josephson junction superconducting contacts MoRe critical current density dependence ballistic theory arXiv" (standard); "Andreev reflection twisted bilayer graphene normal metal superconductor interface theory arXiv 2023 2024 2025" (standard); `"specular Andreev" "twisted bilayer graphene"` (extended). Pages fetched (4, two for each sub-question; all OK):
- arXiv:2509.04841: abstract page only (stored copy).
- arXiv:2405.03571v2 HTML: about the first 40 k of 74 k characters verbatim, the rest summarised.
- arXiv:2003.02577v1 PDF: full text, but figures not viewed.
- arXiv:2412.10640v3 PDF: full text, but figures not viewed.

Rows marked *title only* or *not fetched today* must be read before any novelty claim.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Beenakker, PRL 97, 067007 (2006), [cond-mat/0604594](https://arxiv.org/abs/cond-mat/0604594) (not fetched today; read for I5) | Dirac-BdG NS theory | specular AR for E_F < Δ | single cone with fixed v; no puddles | validation limit (I5) |
| Efetov et al., Nat. Phys. 12, 328 (2016), [arXiv:1505.04812](https://arxiv.org/abs/1505.04812) (title only today) | BLG/NbSe2 vdW junction experiment | first specular interband AR | Bernal BLG only; window set by sample quality | the data point at "no twist" (I5's digitisation target) |
| Sainz-Cruz et al. (search result pairs it with PRL 131, 016003, 2023; journal ref unverified), [arXiv:2211.11389](https://arxiv.org/abs/2211.11389) (partly read 11-22) | TB BTK for STM/superconducting-TBG, s vs f wave | sub-gap peak signatures at the magic angle | magic angle only, TBG as the superconductor; no non-magic Dirac regime with an external SC | TBG tight-binding set-up |
| W.-T. Lu & Q.-F. Sun, [arXiv:2509.04841](https://arxiv.org/abs/2509.04841) (2025, abstract read) | AA-stacked BLG/SC junction | cone-dependent retro vs specular AR, tuned by interlayer potential | AA stacking, no twist, no v*(θ), no puddles, no data | the "two cones → separate AR channels" framing; TBG at large θ has two cones per valley |
| R. Kundu & A. Kundu, [arXiv:2405.03571](https://arxiv.org/abs/2405.03571) (IIT Kanpur; partly read) | S/minimally-twisted BLG/S, Chalker–Coddington network of domain walls | 4π-periodic current; specular AR "suppressed" (1D modes) | θ ≪ 1° only; no v*(θ) Dirac regime; no data | marks the small-θ end where the Dirac picture fails |
| Rui, Sun, Kang, Peng, Liu, Xu, Jpn. J. Appl. Phys. (doi:[10.7567/1347-4065/ab641d](https://doi.org/10.7567/1347-4065/ab641d)), [arXiv:2003.02577](https://arxiv.org/abs/2003.02577) (read) | Al–TBG(≈12°)–Al junction, L ≈ 170 nm; I_c(T), Fraunhofer, MAR | interface transparency 0.79 from excess current; I_c at fixed V_g only | 12° means v* ≈ v0, so this is the "no renormalisation" end; no gate sweep | **published TBG–SC data**: I_cR_N(T) and Tr as the large-θ anchor |
| Sharma et al., ACS Nanosci. Au (doi:[10.1021/acsnanoscienceau.4c00080](https://doi.org/10.1021/acsnanoscienceau.4c00080)), [arXiv:2412.10640](https://arxiv.org/abs/2412.10640) (read) | MoRe/BLG/MoRe ballistic JJs, L = 400–700 nm | I_c ∝ exp(−k_BT/δE), δE = ħv_F/(2π(L+ξ)); v_F(V_g) extracted | Bernal BLG; no twist | **the method to turn I_c(T) into v_F**, so a twisted JJ measures v*(θ) |
| Bistritzer & MacDonald, PNAS 108, 12233 (2011), [arXiv:1009.4203](https://arxiv.org/abs/1009.4203) (not fetched today) | continuum model of TBG | v*(θ) formula, magic angle | — | v*(θ), w ≈ 110 meV |

**Wedge:** none of the works found puts the three pieces together: the non-magic Dirac regime of TBG with v*(θ), a puddle-limited specular-AR criterion, and an external (deposited or vdW) superconductor. The closest are Lu & Sun (cone-resolved AR, AA, no twist) and Sainz-Cruz (TBG junctions, magic angle only). Novelty is **unconfirmed**. Before any claim: a targeted search on "Andreev" + "twist angle" + "Fermi velocity", and a read of Efetov 2016's discussion of the puddle criterion. The idea would be KILLED (prior art) if a paper already gives the specular-AR window vs twist angle.

## Stage 2 — Mechanisms

1. **v*(θ) renormalisation.** It sets δE_puddle ∝ v* and the Thouless energy ∝ v*. This is the lever.
2. **Puddle density n*** (hBN vs SiO2; 10⁹–10¹¹ cm⁻²). δE ∝ √n*, so the window moves with sample quality.
3. **Van Hove / flat-band onset E_vHs(θ).** The Dirac picture needs |E| ≪ E_vHs. This sets the lower end of the window, so the window can close from below.
4. **Contact doping under and next to the SC** (I1/I2: ΔE_F ≈ 0.1–0.35 eV, λ ≈ 5 nm). This adds a p–n region the specular electrons must cross, and it is I5's lever, re-used.
5. **Twist-angle disorder δθ** (≈ 0.1° over µm). Near 1.2° this broadens v* strongly, so it is a risk for the narrow window.

## Stage 3 — Options

- **Ambitious:** Kwant TBG–SC junction with a continuum (BM) normal region at θ = 1.2–3°, the I1 contact profile and puddle disorder, mapping dI/dV(V_bias, V_g, θ). Compare with Rui 2020 (12°, Tr, I_cR_N) and, for the JJ observable, a Sharma-style I_c(T) → v* analysis. This would be a thesis Ch 8 core and a PRB/PRApplied paper.
- **MVP (7 EXECUTE days):** (d1) compute v*(θ) and E_vHs(θ) from a numpy BM continuum model (validation: v*/v0 → 1 at θ = 12° and the analytic BM formula at small α). Then compute the window θ_min(n*, Δ) < θ < θ_max(n*, Δ) for Nb, MoRe, Al and NbSe2. (d2–3) Validate the scaling claim with I5's Kwant monolayer NS junction at velocity v*: specular-dip visibility under Gaussian puddles vs δE/Δ. (d4–5) Anchor with data: reproduce Rui 2020's I_cR_N(T) order of magnitude at 12° (ballistic short-junction formula with Tr = 0.79), and Sharma's δE = ħv_F/(2π(L+ξ)) at one V_g. (d6) Add twist disorder δθ. (d7) RESULT and decision.

## Stage 4 — Decision block

| field | decision |
|---|---|
| **Pick** | MVP above. Run it after I5's Kwant NS validation exists, because I9 re-uses that junction. Experiment 1 (BM v*(θ) + window) does not need Kwant and can run first |
| **7-day test** | Does a twist window exist in which δE_puddle(θ) < Δ while E_vHs(θ) > 5Δ, for n* = 10¹⁰ cm⁻² and at least one realistic SC, and does it survive δθ = 0.05–0.1°? |
| **Success metric** | (a) BM v*(θ) reproduces the analytic formula within 2 % for α < 0.2 and → 1 at 12°; (b) a window of width ≥ 0.1° survives for ≥ 1 superconductor with δθ = 0.05°; (c) Rui 2020's 12° I_cR_N is reproduced within 2× with v* = v0 and Tr = 0.79 (data anchor) |
| **Kill condition** | No window: for every SC and n* ≥ 10¹⁰ cm⁻², δE_puddle < Δ only where E_vHs < 5Δ, or the window is narrower than δθ = 0.05°. Or prior art already gives the specular-AR window vs twist angle → KILLED (prior art) |
| **Risks** | The window may be below realistic δθ (then a negative note only). Puddle n* in TBG is not well measured (look for an STM value). TBG at θ ≈ 1.2° is close to the correlated regime, where single-particle BM fails. No measured TBG specular-AR data exist, so the data comparison is limited to the JJ/Tr anchors (Rui 2020, Sharma 2024) and Efetov 2016's untwisted point. Kwant itself needs Python 3.11 in the cloud workspace (I5 risk row) |
| **First experiment** | `run_bm_vstar_window.py`: numpy BM continuum (θ = 1.0–12°, w_AA = w_AB = 110 meV, then w_AA/w_AB = 0.8). Extract v*(θ) from the K-point slope and E_vHs(θ) from the M-point band energy. Compute δE_puddle(θ; n* = 10⁹, 10¹⁰, 10¹¹) against Δ for Al (0.18 meV), Nb (1.5), MoRe (1.2) and NbSe2 (1.0) (values to be cited). Exactly one validation: v*/v0 vs the analytic BM formula at α < 0.2 (and → 1 at 12°) |
