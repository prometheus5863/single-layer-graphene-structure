# I12 — FORGE 2026-12-20: can the derived contact profile predict the electron–hole asymmetry of the critical current in ballistic S–graphene–S junctions, with nothing fitted to supercurrent data?

**Origin.** Sunday FORGE (mode rule). The seed list S1–S4 is used up (I6, I7, I5/I9, I8). I11 derived the contact potential of an S–graphene–S junction from gate-screened Poisson + Thomas–Fermi electrostatics. It was killed on 12-19 on Calado (L_app ≥ L at every U_c, so Calado's ≈ 100 nm/side shortening is not edge-contact electrostatics). Its Ben Shalom result survives: on 12-17 the derived profile fitted the normal-state cavity length L_pn(n) (Supp. Fig. S3a) with RMS 0.050, using the src W-rule Nb level and no fitted parameter, and on 12-19 Ben Shalom's text confirmed the gate-zero convention (ΔV_g from the NP) that fit relies on. That fit only covers the **normal state**. Every SGS paper also reports the **supercurrent** on the same devices. In each one I_c is much smaller on the hole side, and on that side it oscillates with the Fabry–Pérot (FP) period. I12 asks whether the same derived profile predicts I_c(n), the hole/electron ratio I_c(−|n|)/I_c(+|n|), and I_cR_N(n) with nothing refitted. That would be a second, independent observable on a profile that was fixed elsewhere.

Builds toward the registered title (quantum transport in TBG–superconductor junctions): this is the Josephson observable of an S–graphene–S junction, computed on a measured contact. The TBG version swaps the normal-region Hamiltonian (I9's BM v*(θ)) and keeps everything else.

## Stage 1 — Prior art

Searches (4, all standard):
- "ballistic graphene Josephson junction critical current p-n asymmetry contact doping self-consistent electrostatics theory"
- "graphene Josephson junction IcRn gate dependence npn cavity Klein tunneling critical current asymmetry electron hole arXiv"
- "Borzenets 2016 ballistic graphene Josephson junctions short to long junction regimes IcRn Thouless"
- "graphene Josephson junction critical current hole side suppression contact-induced pn junction tight-binding simulation electrostatic potential fit data"

Pages fetched (1, OK; ar5iv copy, first 100 kB of 223 kB read): arXiv:1612.06895 (Nanda et al. 2017). Rycerz 2026 was read in full on 12-14 (I10). Rows marked *snippet only* must be read before a novelty claim.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Titov & Beenakker, PRB 74, 041401(R) (2006), [doi:10.1103/PhysRevB.74.041401](https://doi.org/10.1103/PhysRevB.74.041401) (cited via Rycerz 2026) | Dirac–BdG, short ballistic SGS junction, rectangular potential | eI_cR_N/Δ ≈ 2.08 at the Dirac point → 2.44 at high doping | rectangular step only; no contact doping, no pn | **the exact validation limit** (uniform sheet, short junction) |
| Rycerz 2026, [arXiv:2603.01269](https://arxiv.org/abs/2603.01269) (read in full 12-14) | numerics for S–g–S with a gate-shaped longitudinal profile V0\|2x/L\|^m, from rectangular to parabolic; unipolar and tripolar (npn) regimes | in the tripolar regime both G_N and I_c are suppressed as the profile smooths, but I_cR_N stays near 2.1–2.4 | **gate** profile with fixed edges, no metal-contact doping, no comparison with any measured device | the I_cR_N-is-robust result: this predicts the **ratio** I_c(−n)/I_c(+n) tracks G_N(−n)/G_N(+n). A useful null model |
| Nanda et al., Nano Lett. 17, 3396 (2017), [arXiv:1612.06895](https://arxiv.org/abs/1612.06895) (fetched) | dc-SQUID current–phase relation of hBN/graphene/MoRe JJs; nearest-neighbour TB BdG with step Δ and "n-doping from the superconducting contacts" up to hand-set x1, x2 (L* = x2 − x1) | computed skewness S ≈ 0.23 (p side, FP) vs 0.27 (strongly n side): qualitative agreement; near-CNP suppression not reproduced | doping extent **hand-set**, no electrostatics; compares skewness only, not I_c(n) magnitude or the p/n ratio (in the part read) | TB BdG geometry; their MoRe numbers (Δ ≈ 1.2 meV, ξ0 = 548 nm) |
| Calado et al., Nat. Nanotechnol. 10, 761 (2015), [arXiv:1501.06817](https://arxiv.org/abs/1501.06817) (*snippet*; fetched 12-14 for I10) | MoRe edge-contacted hBN/graphene JJs, L 0.3–1.5 µm | I_c considerably smaller on the hole side (npn); FP oscillations in I_c and retrapping current | contact n-doping is "conjectured", not modelled | **data**: I_c(V_g) and FP periods for devices whose L_FP I11 already targets |
| Ben Shalom et al., Nat. Phys. 12, 318 (2016), [arXiv:1504.03286](https://arxiv.org/abs/1504.03286) (*snippet*; PDF digitised 12-15 for S3a) | Nb–graphene–Nb, several L, high-mobility hBN | R_n much higher on the hole side from pn junctions at the Nb contacts; quantum (FP) oscillations of I_c | no model of the contact profile | **data**: I_c(ΔV_g) / I_cR_n on the same L ≈ 0.25 µm device whose S3a I11 fits (figure number to confirm on fetch) |
| Borzenets et al., PRL 117, 237002 (2016), [arXiv:1604.07320](https://arxiv.org/abs/1604.07320) (*snippet*) | encapsulated hBN/graphene JJs, short to long regime | long junctions: I_c ∝ exp(−k_BT/δE), δE set by the cavity level spacing and density-independent; FP on the hole side from n-doped contacts | no contact-profile model | a second I_c(n) dataset; the δE ∝ level spacing link to L* (superconductor to confirm on fetch) |
| Black-Schaffer & Doniach, PRB 78, 024504 (2008), [arXiv:0803.3574](https://arxiv.org/abs/0803.3574) (*snippet*) | self-consistent **pairing** (TB BdG) in ballistic SGS | CPR almost unchanged; I_c magnitude enhanced; L-scaling L^−1 → L^−1.3 (undoped) | self-consistent in Δ, not in electrostatics; no pn | tells us where non-self-consistent Δ is enough (ratios, not magnitudes) |

**Wedge.** In the works found, the contact-induced npn cavity of an SGS junction is either hand-set (Nanda: x1, x2; Calado/Ben Shalom/Borzenets: conjectured) or gate-shaped with fixed edges (Rycerz). None takes a contact profile derived from electrostatics and fixed on a **normal-state** observable (I11's S3a L_pn), then predicts the **supercurrent** hole/electron asymmetry and FP modulation on the same device with no refit. Not killed. Owed before a novelty claim: a targeted search for "Josephson + contact doping + Poisson/Thomas–Fermi"; Nanda's SI (edge-contact model); the full Calado and Ben Shalom I_c figures.

## Stage 2 — Mechanisms (levers that decide the outcome)

1. **Klein-filtered pn transmission T_n(k_y)** at the two contact junctions. On the hole side each junction passes mostly near-normal modes, so the junction behaves as a mode filter. This sets G_N(−n) and, through the Beenakker short-junction sum, I_c(−n).
2. **Junction smoothness vs Fermi wavelength.** The derived profile sets the pn width (I11: far tail x^−1.9). A smooth junction (width ≫ λ_F) filters more strongly (Cheianov–Fal'ko), so the p/n ratio is a direct read of the profile shape.
3. **FP phase between the two pn junctions.** The modulation depth and period of I_c(−n) follow from L_pn(n). I11 already fixes L_pn(n) on S3a, so the period is a parameter-free check.
4. **Short vs long junction (L/ξ).** Ben Shalom (L ≈ 0.25 µm, Nb ξ ≈ 0.5–0.7 µm) is close to short, where I_c = max_φ (eΔ/2ħ) Σ_n T_n sin φ / √(1 − T_n sin²(φ/2)) holds. Calado (1–1.5 µm, ξ0 = 548 nm) is long, and needs full BdG (Kwant) or a Thouless-energy (δE) form.
5. **Switching vs critical current, and finite T.** Measured "I_c" is a switching current (premature switching, thermal smearing). This hits the absolute magnitude more than the p/n **ratio**, so the ratio is the primary metric.

## Stage 3 — Options

- **Ambitious:** a Kwant BdG I_c(n, T) for S–(derived profile)–S on Ben Shalom's several L (Calado needs a non-electrostatic contact model, per I11's kill), then on a TBG normal region (BM v*(θ), I9) at Rui 2020's 12° Al–TBG device. That gives one paper: electrostatics → cavity → supercurrent, single and twisted layer.
- **MVP (≤ 7 EXECUTE days):** Ben Shalom only, short-junction limit. Steps: (i) take I11's solved potential at the src W-rule Nb level and at the S3a-best U_c (both fixed by I11, no refit); (ii) compute k_y-resolved normal transmissions T_n(n_g) by transfer matrix / Kwant normal state; (iii) apply the Beenakker sum to get I_c(n), R_N(n) and the ratio I_c(−|n|)/I_c(+|n|); (iv) digitise Ben Shalom's I_c(ΔV_g) (or I_cR_n) on the L ≈ 0.25 µm device and compare. The null model is Rycerz's "I_cR_N constant", i.e. the ratio equals the G_N ratio. Real signal: does the derived profile beat a flat-ratio null and a hand-set step?

## Stage 4 — Decision block

| | |
|---|---|
| **Pick** | MVP: short-junction Beenakker sum on I11's derived Nb profile, Ben Shalom L ≈ 0.25 µm device, no refit |
| **7-day test** | predicted I_c(−\|n\|)/I_c(+\|n\|) and FP period of I_c on the hole side vs digitised Ben Shalom I_c(ΔV_g) |
| **Success metric** | (a) with U_c fixed by I11 (no refit), the predicted p/n I_c ratio is within 30 % of the data at ≥ 4 of 6 densities; (b) hole-side I_c FP period within 15 %; (c) beats the hand-set abrupt-step model (same n_c) on RMS log ratio |
| **Kill condition** | (1) prior art already computes I_c(n) on an electrostatically derived contact profile and compares it with SGS data; (2) with no refit the p/n ratio is off by > 2× at ≥ 4 of 6 densities; (3) no digitisable I_c(n) or I_cR_n(n) curve for a device with known L within 3 EXECUTE days |
| **Risks** | the profile is validated on one device only (I11 was killed on Calado, so I12 stays on Ben Shalom; a second device needs a different contact model); L/ξ ≈ 0.4–0.5 is only marginally short; switching current < I_c (ratio metric mitigates); Ben Shalom's I_c figure may give I_cR_n only (fine: R_n is computed too); Δ_Nb under the contact uncertain |
| **First experiment** | `run_ic_short_junction.py`: import I11's solver from `research/I11-.../run_tf_poisson_sgs.py` (src unchanged); transfer-matrix T_n(k_y) through the solved potential; Beenakker short-junction I_c and R_N vs n_g. **Validation:** uniform sheet (no contact step), short junction, high doping → eI_cR_N/Δ = 2.44 (Titov–Beenakker 2006; 2.08 at the Dirac point) |

**Scheduling.** I11 is killed (12-19), but its Ben Shalom solver (`run_tf_poisson_sgs.py`) is committed and validated, so I12 day 1 is self-contained. Live after this forge: I9 (new, 0 days) and I12 (new, 0 days).
