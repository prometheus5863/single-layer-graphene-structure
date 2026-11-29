# I7 — FORGE 2026-11-29: photo-thermoelectric (PTE) term in the Ch6 collection kernel, on the I1/I2 contact doping profile

Seed S2. The Ch6 collection kernel (`src/graphene_photodetector_collection_model.py`) collects photocarriers only through the built-in field of the contact doping profile (photovoltaic/photoelectric, PV/PE). It has no thermoelectric term, even though hot-carrier PTE is the dominant mechanism at graphene junctions in most of the literature.

**Candidate claim (to be tested):** adding a Mott-formula PTE term to the same per-metal doping profile (I2's W → ΔE_F rule and I1's gate-tuned edge) predicts, for each metal, which mechanism dominates the contact photocurrent and at which gate voltage it changes sign. This can be checked against published Au line profiles.

## Stage 1 — Prior art

Searches (2, standard):
- "photothermoelectric versus photovoltaic metal-graphene contact photocurrent line profile Seebeck doping profile model"
- "Echtermeyer 2014 photothermoelectric and photoelectric contributions metal-graphene-metal photodetectors"

Pages fetched (2), both OK but partial:
- ar5iv 1402.1266: the first 40 k of 211 k characters verbatim, the middle summarised by the fetch tool, and the last 71 k not read.
- arxiv.org/pdf/1411.5665: 40 k of 48 k characters verbatim.

**Note:** ar5iv HTML and this arxiv.org PDF were reachable today through the fetch tool. On 11-25, arxiv.org PDFs were proxy-blocked from the shells.

Rows marked *not fetched today* are cited from standard references. They must be checked before any novelty claim.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Echtermeyer, …, Lidorikis, Novoselov, Ferrari, Nano Lett. 14, 3733 (2014), arXiv:[1402.1266](https://arxiv.org/abs/1402.1266) (fetched, partial) | Au metal–graphene–metal photodetectors: photovoltage maps at 457–1550 nm, polarisation dependence, PTE+PE model with a built-in potential U(x) | contact p-doping ≈ 60 meV, gate-pinned, with a gradient extending ≈ 100–200 nm from the pad edge; sign reversal at V_g − V_D = −5 V (633 nm); PE fraction ≥ 21 / 25 / 53 % at 633 / 785 / 1550 nm (*from the summarised part*) | **Au only**; doping amplitude and width set by hand, with no W → doping rule; PE and PTE not cleanly separable (as they state) | Fig. 5 line profile and the −5 V reversal as digitising targets; the PE-fraction numbers |
| Tielrooij, Massicotte, …, Jarillo-Herrero, van Hulst, Koppens, arXiv:[1411.5665](https://arxiv.org/abs/1411.5665) (2014; journal ref not verified) (fetched, partial) | time-resolved, spectral and gate-dependent photocurrent at graphene–Au interfaces, modelled as PTE only | three regions (pinned contact S, a transition region they call essential, gate-tuned bulk); heating < 200 fs, cooling ≈ 1.2–1.4 ps; contact/junction ratio rises below 600 nm (Au absorption) | PE not treated; Au only; width of the transition region not given | the three-region Seebeck picture; cooling times for the cooling length |
| Xu, Gabor, Alden, van der Zande, McEuen, Nano Lett. 10, 562 (2010), doi:[10.1021/nl903451y](https://doi.org/10.1021/nl903451y) (*not fetched today*) | PTE at a single-/bilayer graphene interface junction | PTE identified as dominant there | not a metal contact | the Mott-formula S(n) treatment |
| Gabor et al., Science 334, 648 (2011), doi:[10.1126/science.1211384](https://doi.org/10.1126/science.1211384) (*not fetched today*) | gate-defined p–n junction photocurrent | six-fold sign pattern vs two gates → hot-carrier PTE | not a metal contact | the sign-pattern test for PTE vs PV |
| Song, Rudner, Marcus, Levitov, Nano Lett. 11, 4688 (2011), arXiv:[1105.1142](https://arxiv.org/abs/1105.1142) (*title only, from search*) | theory of hot-carrier transport and photocurrent | cooling-length and PTE response formulae | — | the ΔT(x) equation with cooling length ξ |
| Mueller, Xia, Freitag, Tsang, Avouris, PRB 79, 245430 (2009), doi:[10.1103/PhysRevB.79.245430](https://doi.org/10.1103/PhysRevB.79.245430) (*not fetched today*) | scanning photocurrent at metal contacts in GFETs | contact band bending of ≳ 100 nm from line profiles, read as PV | PTE not separated | second set of line profiles to digitise |

**Wedge (narrow):** every work above treats one metal (Au or Ti/Au) and sets the contact doping amplitude and width by hand. The open wedge is a **per-metal** prediction from one shared W → ΔE_F rule and the gate-tuned edge, feeding PE and PTE side by side. The shared rule is I2's (5/5 signs vs Khomyakov 2009); the gate-tuned edge is I1's.

**Tension found today (relevant to I1/I6):** the two profiles disagree.
- Echtermeyer: gradient ≈ 100–200 nm, gate-pinned.
- I1 (11-23 fit to Malec 2011): λ = 27 nm, gate-tuned edge.

An I7 MVP would test I1's profile against a second, independent observable.

## Stage 2 — Mechanisms

1. **Seebeck profile S(x)** from the Mott formula, S ∝ −(π²k_B²T/3e)·d ln σ/dE_F. S changes sign across the CNP, so where the CNP sits inside the doping tail (gate-tuned, I1) sets the sign and the number of PTE lobes.
2. **Hot-carrier cooling length ξ ≈ 0.2–1 µm vs doping length λ.** When ξ ≫ λ, the PTE signal is set by S_contact − S_bulk; when ξ ≲ λ, the full spatial profile matters.
3. **Built-in field ≈ ΔE_F/λ (PV).** It scales as λ⁻¹, so I1's 27 nm gives a field ≈ 5× stronger than Echtermeyer's 100–200 nm. The PV/PTE ratio is therefore a direct test of λ.
4. **Metal absorption at short wavelength** (Tielrooij: below 600 nm) adds a heat source under the pad. It changes ΔT without changing the profile.
5. **Metal choice** sets the sign of ΔE_F (I2), so p- and n-contacts give opposite PTE signs at the same gate voltage. This is the per-metal lever.

## Stage 3 — Options

- **Ambitious:** a combined PE+PTE kernel for the 7 metals in src's table. It predicts a gate × position photocurrent map for each metal, compared against Au (Echtermeyer; Mueller 2009) and against Ti/Au or Pd where line profiles exist. Output: a per-metal map of the dominant mechanism.
- **MVP (≤ 7 EXECUTE days):** Au only.
  - Compute Mott S(x) on two edges: I1's gate-tuned edge (λ = 27 nm) and a pinned 150 nm edge.
  - Solve a 1D heat equation for ΔT(x), with cooling length ξ.
  - Add the result to src's PV kernel by import (src not edited).
  - Compare against Echtermeyer's −5 V sign reversal and the PE fraction at 633 and 1550 nm.

## Stage 4 — Decision block

| Pick | MVP (Au only, two edge models) |
|---|---|
| 7-day test | reproduce Echtermeyer's sign-reversal gate voltage (−5 V at 633 nm) and the PE fraction at 1550 nm with one parameter set (ξ fixed from Tielrooij's cooling time) |
| success metric | sign reversal within ±5 V and PE fraction within 2× of 53 % (1550 nm) for at least one of the two edge models |
| kill condition | neither edge model gets the PE fraction within 2× for any λ in 5–250 nm, or prior art already uses a per-metal work-function rule for PTE+PE |
| risks | Echtermeyer's PE numbers come from the summarised part of the page and need verifying; Fig. 5 may not be digitisable from ar5iv; PTE may dominate so strongly that the comparison cannot discriminate between PV kernels |
| first experiment | Mott S(x) on I1's 11-23 edge plus a 1D ΔT(x) solve. Validation: a uniformly doped sheet gives zero net PTE voltage (exact). Then digitise Echtermeyer Fig. 5 from ar5iv |

## Status decision (2026-11-29)

**Parked at birth, as the weakest of 4.** I1, I5 and I6 are live, and the cap is 3. I7 is the weakest because:
- it does not build toward the registered TBG–SC title;
- its core mechanism split is already published for Au (Echtermeyer 2014);
- each live idea has either progress (I1: 7 experiments; I6: 3) or a direct link to the title (I5).

The λ tension above is logged for I1/I6. **Revisit** when I1 or I6 closes, or if Harsh wants a result for the photodetector chapter.
