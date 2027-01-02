# Research log

One dated entry per daily session: mode, idea, what was done, result in one line, next experiment.

## 2026-11-17 (Tue) — EXECUTE — I2
- **Mode decision:** IDEAS.md uses its own status words (new/checking/running/parked/killed/done) and no row says LIVE. Rows I1, I2 and I4 (not parked) were read as live, which is 3, so today is EXECUTE, not FORGE. Status mapping used from now on: LIVE ≈ new/checking/running, PAPER-READY ≈ done. The forge seeds S1–S4 wait for Sunday 2026-11-22.
- **Idea choice:** none of the three had progress. I2 was picked because its next experiment can be run directly on existing `src/` code.
- **Done:** digitised Giovannetti et al. PRL 101, 026803 (2008) Table I and reran the §4.7 contact-doping model (src unchanged) with facet-matched (111) W. Compared the contact ΔE_F with DFT. Validation: n_contact(W0) = 0 passes.
- **Result:** Au's doping flips n→p (R_extra −161 → +947 Ω·µm). The model matches the DFT doping sign for 5/5 physisorbed metals, with RMS ΔE_F error 0.074 eV. The corrected §4.7 claim "R_extra < 0 for all physisorbed contacts" holds only for Al/Ag once W and W0 come from one source.
- **Next experiment:** I2: second reference (Khomyakov 2009 tabulated ΔE_F) + one experimental Au-contact doping sign, then close I2 and feed the doping into I1/I4.
- **Environment note:** the device VM's /sessions disk was full (0 B free), so the repo was cloned to /tmp/work and scipy/matplotlib were installed with `pip --target /tmp/pylib`. A scratch copy of the figure was left in the connected folder at `_tmp_view/` (deletion is not permitted there).

## 2026-11-18 (Wed) — EXECUTE — I2
- **Mode decision:** not Sunday. Under the status mapping set on 11-17, I1, I2 and I4 count as live (3), so today is EXECUTE. I2 was picked because it has the most progress.
- **Done:** digitised Khomyakov et al. PRB 79, 195425 (2009), Table I, using the printed ΔE_F plus the experimental W_M column. Added one experimental Au doping sign, from STS on polycrystalline Au (Sławińska et al. PRB 85, 235430 (2012), p-type, +0.25 to +0.55 eV). Reran the §4.7 model (src unchanged). Validation: ΔE_F(W0) = 0, which passes.
- **Result:** against the printed DFT values the model gets 5/5 signs, RMS 0.053 eV. Yesterday's W_cov − W_G proxy was itself 0.089 eV off. Au p-type is confirmed by experiment; the model's magnitude of 0.13 eV is below the STS range. With experimental W_M, Au wrongly goes n-type, so W and W0 must come from one source. I2 is closed as **parked (consistency fix done, not PAPER-READY)**. Its doping output feeds I1 and I4.
- **Next experiment:** I1, the TLM fit of total R vs contact spacing on the §4.5 profile, using I2's calc (111) W. The forge on Sunday 2026-11-22 should add seed S1 or S3, because only 2 live ideas remain.
- **Environment note:** /sessions on the device VM is still full (0 B free, shared with other sessions). The repo was cloned to /tmp/hwork instead of $HOME/work, and the /tmp/pylib packages from 11-17 were reused.

## 2026-11-19 (Thu) — EXECUTE — I1
- **Mode decision:** not Sunday. Under the 11-17 status mapping, I1 and I4 are live (2), so today is EXECUTE. I1 was picked because its next experiment was concrete and was set on 11-18. I4 has none yet.
- **Done:** a two-contact TLM simulation on the src doping profile (src unchanged) with calc (111) W for Al, Ag, Cu, Au and Pt. It sweeps the channel length, fits straight lines over three TLM windows, and compares R_c,TLM with the src R_extra. Validation: with n_c = n_bulk, the intercept is 0 and the slope equals R_sheet, which passes.
- **Result:** the kill condition is not hit, because R_c,TLM = 0.48–1.13× R_extra for Al–Au. However, R_extra grows like ln L_j on the 1/(1+x/λ) tail, so the src 1 µm value is an arbitrary cut, and R_c,TLM shifts by ×2–3 with the fit window. The Pt p–n crossing sits at 1.25 µm, outside the src window (+173 Ω·µm at 1 µm vs +4439 at 10 µm). The model predicts visible R_tot(L) curvature for Au, Al and Pt.
- **Next experiment:** I1, digitise a published Au TLM plot (Passi et al. arXiv:1807.04772) and test the predicted curvature against the data scatter. The Sunday 2026-11-22 forge should add S3 (BTK in Kwant) or S1.
- **Environment note:** /sessions is still full (0 B free). /tmp/work from earlier runs belongs to another user, so today's clone is in a fresh mktemp directory under /tmp. The /tmp/pylib packages were reused.

### 2026-11-19 (Thu), continued on Harsh's request — EXECUTE — I1
- **Push:** retried from the cloud workspace. It was refused because the repo is not in that sandbox's authorized repository set, and the device VM blocks git push. The commits stay in `_to_push/2026-11-19/`. The token copy was shredded.
- **Done:** compared the Au TLM simulation with Passi et al. arXiv:1807.04772 (Table 1 R_c, R² > 0.984). No R(L) points were accessible, because the figures, the supplement and arxiv.org were all blocked. Validation: R² = 1 at n_c = n_bulk, which passes.
- **Result:** the comparison is consistent but weak. In a p-channel at −40 V, R(L) stays linear (R² ≥ 0.988), and the junction gives 24–55 % of the measured 519 Ω·µm. The curvature prediction needs n-branch data. The Dirac-point comparison flags the src puddle-σ model.
- **Next experiment:** I1, an n-branch or ambipolar TLM dataset for Au or Pt contacts (Xia 2011 / Nagashio 2009–2010, to be confirmed). The Sunday forge should still add S3.

## 2026-11-20 (Fri) — EXECUTE — I1
- **Mode decision:** not Sunday. Under the 11-17 status mapping, I1 and I4 are live (2), so today is EXECUTE. I1 was picked because it has the most progress; I4 still has no concrete experiment.
- **Done:** found a test of the contact doping tail that the model can fail. Nouchi et al. arXiv:1102.2954 (2011) measure V_NP vs channel length L = 0.4–2.5 µm for Au, Cu and Ag contacts; only the text values could be read. I computed V_NP(L) on the src profile, with src unchanged and calc (111) W. Validation: with n_c = 0 the shift is 0 at every L, which passes. On the way, I1's two-contact superposition was found to go above 1 for L ≲ 2λ, which inverts the gate's leverage mid-channel. It was replaced by a bounded combination.
- **Result:** **0/3 doping signs match** (Au, Cu, Ag). The Au shift of −28 V is reproduced with n_c = +4.5×10¹¹ cm⁻² and λ = 250 nm, so the tail length is plausible and the W → sign rule is what fails here. Nouchi's Cr adhesion layer under Au and the Au-capped Cu/Ag films may explain the reversal, so this is not yet a kill.
- **Next experiment:** I1, digitisable V_NP(L) or R_c(V_g) data for clean contacts (arXiv:1108.3238, clean Au), to settle the sign question. The Sunday 2026-11-22 forge should add S3 (BTK in Kwant).
- **Environment note:** /sessions on the device VM is still full (0 B free), so the clone is in /tmp/hv-work and the /tmp/pylib packages were reused. The subagent fetches of arXiv PDF text and ar5iv worked today. Also read: Huard et al. PRB 78, 121402 (2008), which reports Ti/Au contacts p-doping the channel (R_odd > 0), against Nouchi's Au result. It gives no numbers that can be digitised.

## 2026-11-21 (Sat) — EXECUTE — I1
- **Mode decision:** Saturday, not Sunday. Under the 11-17 status mapping, I1 and I4 are live (2), so today is EXECUTE. I1 was picked because it has the most progress and a concrete next experiment from 11-20.
- **Done:** read the clean-contact dataset named on 11-20, Malec & Davidović PRB 84, 033407 (2011), arXiv:1108.3238. Their Au grains sit directly on SLG with no resist and no adhesion layer. Text values only: p-doping, bulk R max at +85 V, R_c max at +120 V (9.3e12 cm⁻², ΔE_F = 0.35 eV), C_g = 12.4 nF/cm², 35 nm gaps between grains. Ran the 11-20 gap model (src unchanged) with λ as a free parameter. Validation: with n_c = 0, V_NP = 0 at λ = 5/50/250 nm, which passes.
- **Result:** the doping **sign matches** (p), so clean Au now agrees with the model 2/2 and Nouchi's n-type Au points to its Cr underlayer. The contact density is 7× low (model 0.13 eV vs 0.35 eV). **src λ = 250 nm fails:** it pins the 35 nm gap, giving gap neutrality near +29 kV against +85 V measured. The data need λ ≈ 5–15 nm, and with λ that short, Nouchi's −28 V needs an implausible n_c = +4.4e13 cm⁻². The pinned, gate-independent edge in the src profile is the weak point.
- **Next experiment:** I1, a gate-dependent contact profile (C_q-limited, gate-tuned under-contact density; tail screened by the gate per Khomyakov 2010, arXiv:0911.2027), in research/ only. Fit Malec and Nouchi with one parameter set, then rerun the 11-19 TLM numbers. The forge on Sunday 2026-11-22 should add S3 (BTK in Kwant).
- **Environment note:** /sessions on the device VM is still full (0 B free), so the clone is in /tmp/hv-mnhj (shallow, blob-less, sparse: research/ + src/). The device network was too slow to pip-install scipy (37 MB wheel timed out). The calculation therefore ran in the cloud workspace on raw copies of the src files (unchanged), and the outputs were copied to the device via the connected folder's `_tmp_transfer/2026-11-21/` (deletion is not permitted there, so the copy remains).

## 2026-11-22 (Sun) — FORGE — S3 → I5, S1 → I6
- **Mode decision:** Sunday (IST), so today is FORGE. Two candidates were forged from the seed list: S3, because it serves the registered TBG–SC title, and S1, because I1's 11-21 finding (λ ≈ 5–15 nm, shorter than the mean free path) makes the src diffusive R_extra suspect. Adding both would make 4 live ideas (I1, I4, I5, I6), so **I4 was parked as superseded by I5**. I5's step 1 is I4's next experiment. S2 (photo-thermoelectric) and S4 (failure taxonomy) wait for a later forge.
- **Done:** Stages 1–4 for both candidates. There were 4 web searches and 4 pages fetched (2 per candidate). All four fetches worked. arXiv:1605.04254 was abstract only, and arXiv:2211.11389 was about the first 16 % verbatim with the rest summarised. Several prior-art rows are title-only and are marked that way in the FORGE files. Kwant 1.5.0 was confirmed to build in the cloud workspace (Python 3.11 venv via uv, `--no-build-isolation`, no MUMPS). It does not build on Python 3.13, and the device VM cannot install it because its network runs at about 6 KiB/s.
- **Result:** **I5** (Andreev reflection with the metal-contact doping profile replacing a free step U0) is LIVE. Its novelty is unconfirmed: arXiv:1706.03457 ("role of spatial variation of the CNP") is the closest threat and has not been read yet. **I6** (ballistic vs diffusive junction R) is LIVE with a narrow wedge (Xia 2011 is the closest prior art) and may fold into I1.
- **Next experiment:** EXECUTE Monday. I1 keeps the gate-dependent profile (the most progress). I5's first experiment is the 1706.03457/1801.00620 prior-art read followed by the Kwant NS validation (normal-incidence R_A = 1).
- **Environment note:** /sessions on the device VM is still full (0 B free), and the device network is about 6 KiB/s, so a git clone there did not finish. The repo was cloned and edited in the cloud workspace. The commits were moved to the device as a git bundle through the connected folder (`_tmp_transfer/2026-11-22/`). **The push from the device was refused** (Cowork HTTP 403: only clone and fetch are allowed, as on 11-19), so the commits are in `_to_push/2026-11-22/` (bundle, format-patch and README).

## 2026-11-23 (Mon) — EXECUTE — I1
- **Mode decision:** Monday (IST), and I1, I5 and I6 are live (3), so today is EXECUTE. I1 was picked because it has the most progress and an unblocked next experiment set on 11-21. I5 and I6 have 0 days.
- **Done:** replaced src's pinned contact edge, in research/ only (src unchanged), with a gate-tuned edge. The back-gate charge enters src's own C_q-in-series-with-C_I contact equation, E_F(n)/e + e(n − n_g)/C_I = −(W_M − W0)/e. Fitted Malec 2011 clean Au: the +120 V R_c maximum fixes W − W0, and the +85 V gap maximum fixes λ. Then applied the same parameters to Nouchi 2011 (Au, −28 V). Validation: C_I → 0 gives n_c = n_g (residual 5×10² cm⁻²), which passes after a metric bug was fixed (relative error divided by 1 m⁻² at n_g = 0).
- **Result:** the gate-tuned edge fits clean Au with **W − W0 = 0.59 eV and λ = 27 nm**. src's 0.14 eV puts the R_c maximum at +29 V instead of +120 V, and src's λ = 250 nm now gives +116 V instead of +29 kV. Out of sample, Nouchi's Au magnitude is −15.6 V against −28 V measured (11-21: 4.7× off in n_c); the sign is still opposite (Cr underlayer). Side finding: src's linearised n_c overestimates the exact series solution by 1.8×.
- **Next experiment:** I1, rerun the 11-19 TLM extraction on the gate-tuned edge (λ = 27 nm, Au W − W0 = 0.59 eV) at −40 V and on the n-branch, to retest the kill condition.
- **Environment note:** /sessions on the device VM is still full (0 B free). A git clone into /tmp on the device stalled (no data after 150 s; codeload timed out). The repo was cloned and run in the cloud workspace with src unchanged.

## 2026-11-24 (Tue) — EXECUTE — I1
- **Mode decision:** Tuesday (IST), and I1, I5 and I6 are live (3), so today is EXECUTE. I1 was picked because it has the most progress (4 days) and its next experiment, set on 11-23, was unblocked. I5 and I6 are still at 0 days.
- **Done:** reran the 11-19 TLM extraction on the 11-23 gate-tuned contact edge (Au W − W0 = 0.59 eV, λ = 27 nm). The p-branch at Passi's −40 V was bracketed with n = −2 and −5 ×10¹² cm⁻², and the n-branch used +2 and +5 ×10¹². Three fit windows were used, with src unchanged. The 11-23 functions were copied, not imported, so its outputs are not regenerated. Validation: with C_I → 0 (metal decoupled), R_c,TLM = 1.7×10⁻⁸ Ω·µm (exact value 0) and the slope equals R_sheet. It passes.
- **Result:** the kill condition is **not hit**: R_c,TLM = 0.99–1.11× R_extra, with R² ≥ 0.9996. The 11-19 window and curvature artefact was caused by λ = 250 nm and is withdrawn. What survives is the junction p/n asymmetry, −112 vs +306 Ω·µm at |n| = 2×10¹² cm⁻². On this model, Passi's −40 V R_c is all interface resistance.
- **Next experiment:** I1, digitise a published ambipolar Au TLM R_c(V_g) and compare R_c(n) − R_c(p) with the model's ≈ +420 Ω·µm.
- **Environment note:** /sessions on the device VM is full (0 B free, used by other data). A device clone into /tmp ran at about 10 KB/s and was killed with its shell. The work was done in the cloud workspace; the push goes through a small bundle applied to a blobless shallow clone on the device.

## 2026-11-25 (Wed) — EXECUTE — I1
- **Mode decision:** it is Wednesday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE. I1 was picked because it has the most progress (5 days) and an unblocked next experiment set on 11-24.
- **Done:** searched for a published ambipolar Au TLM R_c(V_g). Two searches, three fetches.
  - Huard et al., PRB 78, 121402 (2008), arXiv:0804.2040, measures exactly the odd part R(n) − R(−n) at Ti/Au and Pd contacts. Only the text was readable. arxiv.org PDFs are proxy-blocked (403) from both the cloud workspace and the device VM, so the figures were not digitised, and `huard2008_text_constraints.csv` holds text values only.
  - Nagashio arXiv:1004.2074 uses Cr/Au and gives per-device R_c only, so it is not usable.
  - Ran a density sweep of ΔR = R_c,TLM(n) − R_c,TLM(p) on the 11-24 gate-tuned Au edge (src unchanged). Validation: C_I → 0 gives ΔR = 1.3×10⁻⁸ Ω·µm (exact value 0). Pass.
- **Result:** the sign matches Huard (electron side more resistive). The density dependence does not. The model falls 11.7× over 1.2–7×10¹² cm⁻² (slope −1.42) because the gate closes the Au p–n junction at 9.3×10¹², whereas Huard report a saturated R_odd there. Caveat: Huard's metal is Ti/Au, and the comparison uses text only. At 8×10¹² the diffusive ΔR reaches the ballistic sharp-junction bound (1.05×), which supports I6.
- **Next experiment:** I6. Compute the ballistic (Klein-filtered, k_y-resolved) junction R on the same gate-tuned edge and test it for saturation over 1.2–7×10¹² cm⁻² (validation: flat profile gives T = 1, the Sharvin limit). I1 resumes once the Huard PDF is available for digitising.
- **Environment note:** /sessions on the device VM is full (0 B free, used by other data). A device clone into /tmp ran at about 15 KB/s and timed out. The work was done in the cloud workspace, and the push goes through a small bundle applied to a blobless shallow clone on the device, as on 11-24.

## 2026-11-26 (Thu) — EXECUTE — I6
- **Mode decision:** it is Thursday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE. I1 is blocked: it needs the Huard 2008 PDF, which is proxy-blocked. Its own 11-25 entry named I6 as the next experiment, so I6 was picked. I5's first step is a prior-art read with 0 days of progress, so it waits.
- **Done:** wrote a k_y-resolved Dirac transfer-matrix (Landauer) calculation through I1's gate-tuned Au contact edge (W − W0 = 0.59 eV; src unchanged, imported) at λ = 5, 15, 27 and 250 nm. Both branches were run over |n| = 0.5–8 ×10¹² cm⁻², alongside src's diffusive R_extra on the same tail. A first forward transfer-matrix version overflowed on the p–n branch and was replaced, before any number was used, by backward propagation of the transmitted state with log-norm renormalisation. Validation: a flat profile gives T = 1 and R = the Sharvin value (relative error 1e-13). PASS.
- **Result:** the transport model matters.
  - On the p–n (n-) branch, R_J/R_extra ranges from 1.4–10× at λ = 5 nm to 0.17–0.62× at 250 nm.
  - On the p–p′ branch, ballistic R_J ≈ 0 while diffusive R_extra < 0, a sign Landauer cannot give.
  - The ballistic p/n asymmetry falls with slope −0.4 to −0.6, against −1.5 diffusive. That is closer to Huard's "saturated" R_odd but not saturated.
  - Neither junction model gives Passi's 519 Ω·µm at −40 V, which points to metal injection.
  - The kill condition was not hit, and success-metric part 1 was met.
- **Next experiment:** I6 day 2. Add R_mg(n_c) using the Chaves 2015 form, with one parameter fixed by Passi, to get a full ambipolar R_c(V_g). Compare it with Malec 2011 and Huard with one parameter set, and read Xia 2011 for prior art first.
- **Environment note:** /sessions on the device VM is still full (0 B free, other data). A device clone into /tmp/hw-work worked quickly today, but the device has no scipy. The calculation ran in the cloud workspace on a fresh clone with src unchanged.

## 2026-11-27 (Fri) — EXECUTE — I6
- **Mode decision:** it is Friday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE.
  - I1 is still blocked on the Huard PDF.
  - I6 has the most recent progress and an unblocked next step, so it was picked.
  - I5 waits, at 0 days.
- **Done:**
  - Added metal injection R_mg as a transmission-line ladder (ρ_c with the src sheet resistance under the metal at n_c). Then R_c = R_mg + ballistic R_J on the gate-tuned Au edge.
  - Fixed the one parameter ρ_c to Passi 2018 at −40 V (519 Ω·µm), then predicted Passi's Dirac-point R_c and Malec 2011's gate ratio with no refit.
  - Read the Xia 2011 abstract.
  - Validation: the uniform ladder equals √(ρ_c R_s)coth(L_c/L_T) to 2×10⁻⁸. PASS.
- **Result:** with one parameter, the predictions split.
  - Malec R_c(0)/R_c(−100 V) comes out at 1.51 at λ = 5 nm (1.76 at 15 nm, 1.93 at 27 nm) against the measured 1.35.
  - Passi CNP/−40 V comes out at 1.80–2.09 against the measured 2.64.
  - Passi's p-side R_c is all injection (R_J < 0.1 Ω·µm).
  - ρ_c is degenerate with the unknown contact length (L_T > L_c).
  - The Xia abstract is Pd only, so the kill condition is not hit.
- **Next experiment:** I6 day 3. Run the diffusive head-to-head: the same fit with src R_extra in place of R_J, and both ratios ballistic vs diffusive at λ = 5/15/27 nm.
- **Environment note:**
  - /sessions on the device VM is full (0 B free, other sessions' data) and /tmp there is not writable, so the clone and calculation ran in the cloud workspace with src unchanged.

## 2026-11-28 (Sat) — EXECUTE — I6
- **Mode decision:** it is Saturday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE. I1 is still blocked on the Huard PDF; I6 has the most progress and an unblocked next step set on 11-27, so it was picked. I5 waits, at 0 days.
- **Done:** ran the diffusive head-to-head (`run_diffusive_head_to_head.py`): the 11-27 one-parameter R_c = R_mg + junction term with the junction term either ballistic R_J or src-style diffusive R_extra, ρ_c refitted to Passi −40 V for each model and each λ = 5/15/27 nm, L_c = 0.5/1/10 µm. Validation: flat profile gives R_extra = 0 exactly and R_c = closed-form TLM (rel. err 6e-8). PASS.
- **Result:** split verdict. Passi CNP/−40 V (2.64): ballistic 1.40–2.09 vs diffusive 0.92–1.36, ballistic closer. Malec 0/−100 V (1.35): ballistic 1.44–2.46 vs diffusive 0.90–1.43, diffusive closer. Success-metric part 2 not met; kill not hit (the models give opposite Dirac-point behaviour, driven by src's negative p-side R_extra, −282 to −1115 Ω·µm at the CNP).
- **Next experiment:** I6 day 4. Find an accessible third clean-Au R_c(V_g) curve (e.g. Nouchi & Tanigaki) and digitise it as a tie-breaker on the n-side shape; if none is accessible, write up the split and decide whether to fold I6 into I1.
- **Environment note:** /sessions on the device VM is full (0 B free, other data) and the device has no scipy; /tmp on the device was writable today and the clone there worked. The calculation ran in the cloud workspace on a fresh clone with src unchanged.

## 2026-11-29 (Sun) — FORGE — S2 → I7, S4 → I8
- **Mode decision:** it is Sunday (IST), so today is FORGE. The two seeds left were forged: S2 (photo-thermoelectric) and S4 (failure taxonomy). I1, I5 and I6 are live, which fills the cap of 3. Each new candidate was compared with the weakest live idea and came out weaker, so both are **parked at birth** and the live set is unchanged.
  - **I7 (S2):** off-title, and Echtermeyer 2014 already gives the PTE/PE split for Au.
  - **I8 (S4):** off-title, and Chiang & He 2026 hold the single-case LLM-physics taxonomy slot.
- **Done:** Stages 1–4 for both candidates. There were 4 web searches and 4 page fetches (2 per candidate), all OK but partial (first ≈ 40 k characters verbatim, the rest summarised). Rows built from titles only are marked as such in the FORGE files.
- **Result:** I7 and I8 are recorded with their wedges (per-metal W rule; longitudinal git-timestamped latency by detector class), kill conditions and first experiments. One finding carries over to the live ideas: **Echtermeyer 2014 (arXiv:1402.1266) reports a gate-pinned Au doping gradient of ≈ 100–200 nm.** That is in tension with I1's gate-tuned λ = 27 nm, which I6 also uses.
- **Next experiment:** EXECUTE Monday. I6 day 4 (third clean-Au R_c(V_g) tie-breaker, set on 11-28). For I1: ar5iv HTML was reachable today through the fetch tool, so try `ar5iv.arxiv.org/html/0804.2040` for the Huard figures before asking Harsh for the PDF. I5 remains at 0 days.
- **Environment note:** /sessions on the device VM is full (0 B free). /tmp/hw-work was a stale 11-26 clone owned by another user, so the work went into a fresh blobless clone in a new /tmp directory. The blob fetch kept disconnecting, so commits were built with a temporary index (`write-tree --missing-ok`), touching only research/ files. No computation was run today.

## 2026-11-30 (Mon) — EXECUTE — I6
- **Mode decision:** it is Monday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE. I1 is still blocked on the Huard figures, and the ar5iv route suggested on 11-29 was not tried today. I6 has the most progress and an unblocked next step (the tie-breaker), so it was picked. I5 waits, at 0 days.
- **Done:**
  - Searched for a third accessible clean-Au R_c(V_g) curve (2 web searches). No new accessible dataset was found.
  - The ar5iv image of Malec 2011 Fig. 3B (arXiv:1108.3238) was proxy-blocked from both shells but opened in the device's built-in browser. Its pixels were digitised in-page into `malec2011_fig3b_digitised.csv` (axes calibrated on the ticks, median of 4 field curves, 2.5 V bins, source cited in the header).
  - Ran `run_malec_curve.py`: the 11-28 one-parameter model (ρ_c refitted to Passi −40 V per model, λ and L_c), compared with the full curve by shape.
  - Validation: digitised R_c(0 V) = 911 Ω vs text 915 Ω (4×10⁻³). PASS.
- **Result:** the tie is still not broken.
  - Ballistic fits the p-branch rise better (RMS log error 0.15–0.23 vs 0.26), but its peak is a narrow spike 19–26× R(−92.5 V); the data peak is broad, at 5.54×.
  - Diffusive has the single best full-curve case (0.21, at λ = 5 nm, L_c = 10 µm), but its total R_c goes ≤ 0 near the CNP in 5 of 9 cases (λ ≥ 15 nm).
  - Both models jump about 2× at V_g = 0, which the data do not show. So the 11-27 "V_g = 0 is channel-neutral" mapping is wrong for Malec, whose bulk maximum is at +85 V. Every earlier Malec ratio inherits this.
- **Next experiment:** I6 day 5. Rerun the Malec curve with the channel CNP at +85 V (W − W0 unchanged), then check the 0 V step, the peak position and the peak height (within 2×). If neither model passes, write up the split and fold I6 into I1.
- **Environment note:**
  - /sessions on the device VM is full again (0 B free), and /tmp/work there belongs to another user. The device clone went into /tmp/hw-<uid>.
  - The computation ran in the cloud workspace on a fresh clone, with src unchanged.
  - Commits were moved to the device as a git bundle for the push.

## 2026-12-01 (Tue) — EXECUTE — I6
- **Mode decision:** it is Tuesday (IST) and three ideas are live (I1, I5, I6), so today is EXECUTE. I6 has the most progress and an unblocked next step (set on 11-30), so it was picked. I1 is still waiting on the Huard figures, and I5 is at 0 days.
- **Done:** ran `run_malec_cnp85.py`. It is the 11-30 model with Malec's gate re-zeroed at the measured gap-channel CNP, so n_g = C_g(V_g − 85 V)/e, with W − W0 unchanged. The sweep was extended to +400 V to locate the model's contact peak.
  - Validation: with V0 = 0 the code reproduces all 18 rows of the 11-30 results (worst deviation 2.8e-6). PASS.
- **Result:** the 0 V step is gone, but the model contact peak moves from 120 V to 205 V.
  - 0/9 cases per model get the 120 V peak within 2×.
  - Ballistic has the best shape so far (RMS 0.238 at λ = 27 nm, L_c = 10 µm).
  - Diffusive gives R_c ≤ 0 near the CNP in 5/9 cases.
  - The peak failure is in the shared calibration DV_AU = −0.59 eV. The correct zero needs ≈ −0.17 eV.
  - By the 11-30 rule, **I6 is folded into I1 and parked.** The kill condition was not hit.
- **Next experiment:** I1, now unblocked. Recalibrate DV on Malec's +85 V zero (n_c = 0 at n_g = +2.71e12 cm⁻²) and rerun the Malec shape with both junction terms. Then check that DV against Passi's 2.64 and against I2's W − W0. Live ideas are now I1 and I5 (2), so Wednesday is EXECUTE.
- **Environment note:**
  - /sessions on the device VM is full again (0 B free, other sessions' data), so the device clone went into /tmp/hv-work.
  - The device has no scipy, so the computation ran in the cloud workspace on a fresh clone, with src unchanged.

## 2026-12-02 (Wed) — EXECUTE — I1
- **Mode decision:** it is Wednesday (IST) and two ideas are live (I1, I5), so today is EXECUTE. I1 has the most progress and an unblocked next step (set on 12-01 when I6 was folded in), so it was picked. I5 waits, at 0 days.
- **Done:** ran `run_malec_dv_recal.py` (I1 experiment 8). This is the 12-01 Malec model (CNP at +85 V, ρ_c refitted to Passi −40 V) with the Au contact step re-chosen so the contact edge is neutral at the measured 120 V peak: DV* = −e n_g*/C_I = −0.172 eV (was −0.59). The exactly neutral contact bin diverges in the ballistic model, so bins with |n_c| < n_puddle are averaged over n_c = ±n_puddle, as the channel CNP already was.
  - Validation: closed-form DV* vs the numerical root of the edge equation, |diff| 2.2e-7 eV, below the solver resolution of 2.3e-6 eV. PASS.
- **Result:** the 0.59 eV was a gate-zero artefact. The recalibrated W − W0 = 0.17 eV matches the DFT Au(111) value of 0.14 eV (1.23×). Best Malec shape RMS is 0.145 (ballistic) and 0.152 (diffusive), down from 0.238 and 0.396. Peak height is within 2× in 12/18 cases, and diffusive R_c ≤ 0 is gone. But the peak position is untestable under the flat regularisation window (97–143 V). The ungated contact shift is 0.11 eV, below DFT (0.19–0.26) and STS (0.25–0.55), and Passi's CNP ratio is still 1.25–1.85 vs 2.64.
- **Next experiment:** I1. Use a Gaussian puddle average of the contact edge so the peak position can be tested. Then rerun Malec and the 11-25 p/n asymmetry sweep at DV* (the n-branch junction now closes at 2.7e12 cm⁻²).
- **Environment note:** /sessions on the device VM is full again (0 B free) and the device network is slow (~30 kB/s, a full clone timed out). The computation ran in the cloud workspace on a fresh clone, with src unchanged. Commits were moved to the device as a git bundle for the push.

## 2026-12-04 (Fri) — EXECUTE — I1
- **Mode decision:** it is Friday (IST) and two ideas are live (I1 running, I5 new), so today is EXECUTE. I1 has the most progress and an unblocked next step (set on 12-02), so it was picked. I5 waits, at 0 days. (There is no 12-03 entry; that day's run did not log.)
- **Done:** ran `run_malec_gauss_edge.py` (I1 experiment 9). The 12-02 flat contact-neutral window is replaced by a Gaussian distribution of the contact-edge density (σ_n = n_puddle). Strips are averaged as parallel conductances, and series averaging is reported as the bracket. Everything else is the 12-02 model (DV* = −0.172 eV, CNP +85 V, ρ_c from Passi −40 V).
  - Validation: Gaussian moments ⟨|n|^±½⟩ at the singular point vs closed forms, rel. err ≤ 9×10⁻⁷. PASS.
- **Result:** the contact peak is now testable. Ballistic at λ = 5 nm peaks at 122.5 V (data 120 V), with height 4.72 vs 5.54 and RMS 0.139 (best yet). At λ = 15 nm the contact-side max is at 110–112.5 V, and at 27 nm there is none, so Malec's peak position picks λ ≈ 5 nm. The parallel rule is undefined for diffusive in 5/9 cases (puddle strips with R_c ≤ 0). The largest residual is the model's ~2× step at the 85 V channel CNP. Passi CNP is unchanged (1.40–1.83 vs 2.64).
- **Next experiment:** I1. Rerun the 11-25 p/n asymmetry sweep at DV*, λ = 5 nm, ballistic, with the Gaussian edge and a Gaussian channel density, and compare it with Huard 2008's sign and saturation.
- **Environment note:** /sessions on the device VM is full (0 B free, other sessions' data), and /tmp/hwork there belongs to another session. The device clone went into a fresh mktemp directory under /tmp. The computation ran in the cloud workspace on a fresh clone, with src unchanged (about 13 min per full run; three runs, see RESULT).

## 2026-12-05 (Sat) — EXECUTE — I1
- **Mode decision:** it is Saturday (IST) and two ideas are live (I1 running, I5 new), so today is EXECUTE. I1 has the most progress and an unblocked next step (set on 12-04), so it was picked. I5 waits, at 0 days.
- **Done:** ran `run_asym_dvstar_gauss.py` (I1 experiment 10). This redoes the 11-25 p/n asymmetry sweep ΔR(|n|) = R_c(+|n|) − R_c(−|n|) on the 12-02/12-04 calibration: DV* = −0.172 eV, ballistic junction, λ = 5 nm, ρ_c from Passi −40 V, L_c = 1 and 10 µm. Both the contact edge and the channel get Gaussian puddles (576 parallel strips per point). No parameter was refitted.
  - Validation: e-h symmetry, so DV = 0 must give ΔR = 0. Result: |ΔR|/R = 0.0. PASS.
- **Result:** the sign matches Huard 2008 at 12/12 densities. Over 1.2–7×10¹² cm⁻², ΔR falls by only 1.7–2.1× (log slope −0.25 to −0.36), against 11.7× (slope −1.42) on 11-25. There is a broad maximum (556–645 Ω·µm) at |n| ≈ 3×10¹², where the n-branch contact goes neutral. ΔR stays above the sharp-junction ballistic bound (1.5–9.4×). The 11-25 "density dependence not supported" finding is superseded. Not PAPER-READY: there is no novelty memo yet, and the Huard data are still text-only.
- **Next experiment:** run the I1 novelty check on the joint Malec + Huard claim and write `NOVELTY-<date>.md`. The Huard 2008 PDF (Fig. 2a/4) is still wanted in the connected folder for digitising.
- **Environment note:** /sessions on the device VM is full again (0 B free, other sessions' data), so the device clone went to /tmp/work. The computation ran in the cloud workspace on a fresh clone (about 18 min), with src unchanged.

## 2026-12-06 (Sun) — FORGE — new candidate → I9
- **Mode decision:** it is Sunday (IST), so today is FORGE. Two ideas are live (I1 running, I5 new). The seed list S1–S4 is used up (I6, I7, I5, I8), so one new candidate was forged instead of two. Adding it brings the live count to 3, the cap, so nothing was parked. A second candidate came up: twisted-JJ Thouless energy δE_T ∝ v*(θ), based on Sharma 2024. It rests on the same lever, so it was folded into I9 as a second observable rather than taking a separate slot. (There is no 12-03 or 12-05 entry; those runs did not log.) [Correction 2026-12-12: the 12-05 run did log. Its entry was still unpushed when this was written and is now above. 12-03 was superseded by 12-04 and never logged.]
- **Done:** Stages 1–4 for I9, written to `research/I9-tbg-twist-specular-window/FORGE.md`. There were 4 web searches and 4 page fetches, all OK: 2509.04841 abstract only; 2405.03571 partial (40 k of 74 k characters verbatim); 2003.02577 and 2412.10640 full text without figures. The table of numbers is a back-of-envelope estimate from the BM formula, not a run.
- **Result:** **I9 is LIVE** (status new). Puddles set a specular-AR floor of δE ≈ 8 meV in untwisted graphene. In TBG this floor scales as v*(θ) and drops below Δ_Nb only near θ ≈ 1.2–1.3°, where E_vHs is still several Δ. That gives a narrow, falsifiable window. No paper found gives the window vs twist angle, but novelty is unconfirmed until a targeted search is done.
- **Next experiment:** EXECUTE Monday, I1: the 11-25 p/n asymmetry sweep at DV*, λ = 5 nm, ballistic, Gaussian edge and channel (set on 12-04). I5 is still at 0 days after 14. I9's experiment 1 (`run_bm_vstar_window.py`) needs no Kwant, so it can run on any day I1 is blocked.
- **Environment note:** /sessions on the device VM is full again (0 B free), so the clone went to /tmp/hwork. No computation was run today.

## 2026-12-07 (Mon) — EXECUTE — I1
- **Mode decision:** it is Monday (IST) and three ideas are live (I1 running, I5 new, I9 new), so today is EXECUTE. I1 has the most progress and an unblocked next step, so it was picked. The 12-06 entry named the p/n asymmetry sweep as next, but that sweep already ran on 12-05 (the 12-05 entry exists). The step actually owed was the novelty check set on 12-05.
- **Done:** novelty check of the joint Malec + Huard claim, written to `research/I1-tlm-on-doping-profile/NOVELTY-2026-12-07.md`. There were 7 web searches and 4 pages read: Hannes 2011, Berdebes 2011, Venica 2018 in full; Chaves 2015 to 58 % verbatim. No fetch failed. No new calculation was run, so no validation was needed.
- **Result:** not killed, but the claim narrows. "R_c peaks where the gate neutralises the contact" is Malec's own reading, and Chaves 2015 publishes the same model class (fitted for Pd/Ni/Ti). Berdebes 2011 already does R_odd with a gate-tuned edge and a ballistic junction, and finds a sign change at neutrality in a dual-gate geometry. What survives: a DFT-consistent single Au step with no per-metal fit; one calibration reproducing both Malec and Huard with no refit; and the single-gate R_odd(n) maximum at n_g*, which must be reconciled with Berdebes. The strength is incremental. It is publishable only if the Huard comparison becomes quantitative. A kill rule for the joint claim was added (digitised Huard off by > 2×).
- **Next experiment:** I1. Digitise Huard 2008 Fig. 2a (TiAu1/TiAu2) through the built-in-browser ar5iv route that worked for Malec on 11-30. Compare it with the 12-05 no-refit ΔR(|n|) and apply the kill rule. If the image does not load, the PDF is needed in the connected folder.
- **Environment note:** /sessions on the device VM is full again (0 B free, other sessions' data), and /tmp/work belongs to another session, so the clone went to a fresh mktemp directory under /tmp.

## 2026-12-08 (Tue) — EXECUTE — I1 → KILLED
- **Mode decision:** it is Tuesday (IST) and three ideas are live (I1 running, I5 new, I9 new), so today is EXECUTE. I1 has the most progress and its 12-07 step was unblocked, so it was picked.
- **Done:** I1 experiment 11.
  - Huard 2008 Fig. 2a (TiAu1, R_odd·w vs n) was digitised from the ar5iv image in the device's built-in browser, using in-page canvas pixels (`huard2008_fig2a_digitised.csv`).
  - Fig. 4 was read at spot values to fix the data-to-model mapping (`huard2008_fig4_spot_values.csv`).
  - The data were compared with the committed 12-05 no-refit ΔR (`run_huard_fig2a_compare.py`). Nothing in src was imported or re-run.
  - Validation: the calibration recovers the printed ticks n = 1–4, max |resid| 0.011 < 0.05. PASS.
- **Result:** **the kill rule is HIT, so I1 is KILLED.**
  - The per-junction quantity is R_odd·w. Huard's Fig. 4 plots it as "r" against the single-junction Eq. 3 bound, and Pd1 sits at 1.09–1.15× that bound. A first pass that used Eq. 2's literal r = 2·R_odd·w found no kill; it was corrected before anything was committed.
  - On this mapping the model is 2.0–3.7× (L_c 1) and 2.5–4.1× (L_c 10) above the data in all 34 bins over 1.2–4.55×10¹².
  - The shape matches (rise 1.19–1.22 vs 1.17) but the magnitude misses by ~2.5×.
  - The thesis material is kept. One post-hoc caveat is flagged for Harsh and not acted on: the under-contact R_mg asymmetry in ΔR.
- **Next experiment:** I5. Read arXiv:1706.03457 and 1801.00620, then build the Kwant k_y-resolved NS junction (validation: normal-incidence R_A = 1, G = 2G_0). The fallback, if I5 is blocked, is I9's `run_bm_vstar_window.py`. Two ideas are live (I5, I9), so the next forge is on Sunday.
- **Environment note:**
  - /sessions on the device VM is full again (0 B free, other sessions' data), so the clone went to a fresh mktemp directory under /tmp.
  - The digitising and the comparison ran on the device. git push from the device VM was refused (Cowork 403, as on 12-05/06/07).
  - The computer then dropped off the bridge before the bundle could be written to `_to_push/`. The same commits were rebuilt on a fresh clone in the cloud workspace (identical script output) and delivered as a bundle and patches in the session.
  - **Not pushed.** The bundle never reached the computer, and the 12-09 run redid experiment 11 independently and pushed it. So the files named above (`huard2008_fig2a_digitised.csv`, `huard2008_fig4_spot_values.csv`, `run_huard_fig2a_compare.py`, `RESULT-2026-12-08.md`) are not in the repo; this entry only records that the 12-08 run happened. Its numbers agree with 12-09 (same per-junction mapping r = R_odd·w; model ~2.5× at L_c 1 µm and ~2.9× at 10 µm over 2–4×10¹² cm⁻²).

## 2026-12-09 (Wed) — EXECUTE — I1 → KILLED
- **Mode decision:** it is Wednesday (IST) and three ideas are live (I1 running, I5 new, I9 new), so today is EXECUTE. I1 has the most progress and an unblocked next step (set on 12-07), so it was picked. (There is no 12-08 entry; that day's run did not log.) [Correction 2026-12-12: the 12-08 run did log. Its entry never reached GitHub that day and was added later; it is above.]
- **Done:** digitised Huard 2008 Fig. 2a (four TiAu1 probe pairs) and Fig. 4 (TiAu1, TiAu2, Pd1, Pd2 and the dashed Eq. 3 line). The ar5iv PNGs were read in the device's built-in browser; the shells are still proxy-blocked. Ran `run_huard_digitised_compare.py` against the 12-05 no-refit ΔR, with no recomputation.
  - Validation: the dashed line's log-log slope is −0.504, against an exact −0.5. PASS.
  - Side finding: Huard's plotted bound is 0.74× the printed Eq. 3.
- **Result:** the 12-07 kill rule is **HIT**, so **I1 is KILLED.** The model is 2.5–3.5× (L_c 1 µm) and 2.9–4.0× (10 µm) above TiAu1 R_odd·w at 6/6 densities over 1.2–4×10¹², and 3.6–4.5× above TiAu2. Sign and shape match: the n = 2–4 log slope is +0.07 for the data and +0.07/+0.12 for the model. Possible revival routes, for Harsh to judge (neither was pre-registered): Huard uses Ti/Au probes, not clean Au; and the plotted bound is 0.74× the printed one.
- **Next experiment:** the live ideas are I5 and I9 (2), so Thursday is EXECUTE. I5: read arXiv:1706.03457 and 1801.00620 (novelty threat). Then build a Kwant k_y-resolved NS junction, validated on normal-incidence R_A = 1 (G = 2G₀).
- **Environment note:**
  - /sessions on the device VM is full (0 B free), and /tmp/work belongs to another session, so the clone went to a fresh mktemp directory under /tmp.
  - The device has no scipy, but none was needed today.
  - A copy of the figure for viewing was left in `C:\scheduled harsh\_session_tmp\` (deleting is not permitted there).

## 2026-12-10 (Thu) — EXECUTE — I5
- **Mode decision:** it is Thursday (IST) and two ideas are live (I5 new, I9 new), so today is EXECUTE. Both were at 0 days. I5 was picked because its next step (set on 12-08 and 12-09) was unblocked and it serves the registered title directly. I9 waits.
- **Done:**
  - The FORGE day-1 novelty reads, written to `research/I5-graphene-sc-andreev-contact-doping/NOVELTY-2026-12-10.md`. There were 3 searches and 2 page fetches, both OK: arXiv:1706.03457 (PDF) and arXiv:1801.00620 (ar5iv).
  - I5 experiment 1: `run_ns_kwant_ky.py`, a k_y-resolved monolayer-graphene NS junction in Kwant (honeycomb BdG, wraparound, armchair interface). It already carries the exponential contact-tail hook.
  - Validation: normal incidence R_A = 1, with max deviation 2.7×10⁻⁴. PASS.
- **Result:** I5 is not killed, but the wedge narrows. Takane 2017 already does the work-function-motivated exponential tail with a λ sweep in **bilayer** graphene, with only a qualitative data comparison, and finds no λ dependence for λ ≥ 40 nm. That leaves monolayer graphene, a per-SC ΔE_F, and a quantitative fit. The builder works. One lattice artefact turned up: an atomically abrupt armchair step gives R_A = 0.87–0.89 through K↔K′ scattering, so steps are rounded over 3a. Success metric (a) is not yet tested.
- **Next experiment:** I5. Run the λ sweep (0, 5, 15, 40 nm) of the k_y-integrated G_NS(eV)/G_N at the I2 ΔE_F for Nb, Al and NbSe2, with Δ lowered to 0.002–0.003t. Validation: λ = 0, E_F ≫ Δ, eV → 0, against Beenakker's closed form. I9's `run_bm_vstar_window.py` is the fallback.
- **Environment note:**
  - /sessions on the device VM is full again (0 B free, other sessions' data), so the device clone went to /tmp/work.
  - Kwant needs numpy < 2 and Cython < 3.1 to build (`uv venv -p 3.11`, then `uv pip install setuptools "numpy<2" "scipy<1.14" "cython<3.1"`, then `uv pip install --no-build-isolation kwant`). The computation ran in the cloud workspace on a fresh clone, with src unchanged.

## 2026-12-11 (Fri) — EXECUTE — I5
- **Mode decision:** it is Friday (IST) and two ideas are live (I5 running, I9 new), so today is EXECUTE. I5 was picked because it has the most progress and its next step (set on 12-10) was unblocked.
- **Done:** I5 experiment 2, `run_ns_lambda_sweep.py`. This is the λ sweep (0, 5, 15, 40 nm) of the k_y-integrated G_NS(eV)/G_N, with the under-contact level taken from src's W-rule (Al +0.48, Nb +0.46, NbSe2 −0.30 eV), Δ = 0.003t, and μ_N = 0.5Δ.
  - Validation: λ = 0, eV → 0, G_NS/G_N0 = 1.342–1.350 against the exact 4/3 (Beenakker 2006). Max error 1.2 %, PASS.
- **Result:** the specular dip at eV = μ_N survives for every SC and every λ. Its visibility moves by ≤ 1.7 % over 0–40 nm, because it is set by the gate-tuned N-side DOS zero and not by the contact doping. Success metric (a) is met at E_F ≫ Δ; (b) is not met. Kill clause 2 is close but not formally hit, since 100–250 nm is untested. The profile does reshape the line shape: the NbSe2 p–n tail drops G_N/G_N0 from 0.86 to 0.61 and raises G_NS/G_N(0.9Δ) by 58 %. Al and Nb are indistinguishable. Re-scoping I5 to the line shape is flagged as Harsh's call.
- **Next experiment:** I5 at λ = 100 and 250 nm, dip energies only, NbSe2 first, to close kill clause 2. If it hits, I5 is KILLED, and I9's `run_bm_vstar_window.py` is next.
- **Environment note:** /sessions on the device VM is full again (0 B free), so the device clone went to /tmp/work. The computation ran in the cloud workspace on a fresh clone, with src unchanged. The validation reference (R_A = cos²α → 4/3) was cross-checked with a throwaway continuum Dirac-BdG matching script (not committed).

## 2026-12-12 (Sat) — EXECUTE — I5 → KILLED
- **Mode decision:** it is Saturday (IST) and two ideas are live (I5 running, I9 new), so today is EXECUTE. I5 was picked because it has the most progress and its next step (set on 12-11) was unblocked.
- **Done:** I5 experiment 3, `run_ns_long_lambda.py`. This is λ = 100 and 250 nm at the dip energies (E/Δ 0.1, 0.45–0.55, 0.9) for NbSe2 and Al, on the unchanged 12-11 builder. Nb was skipped because it matched Al on 12-11. The λ = 0–40 nm references were re-derived from the committed 12-11 CSV on the same energies.
  - Validation: the 250 nm geometry with Δ = 0 and μ_c = μ_N is a uniform sheet, and G_N/G_N0 = 1.000000 against an exact 1. PASS.
- **Result:** **kill clause 2 is HIT, so I5 is KILLED.** Over λ = 5–250 nm the dip visibility moves by at most 4.2 % (NbSe2, 250 nm) and 0.9 % (Al), against a 10 % threshold. The gate-set N-side DOS zero pins the specular dip. What the profile does change is the line shape: for NbSe2, G_N/G_N0 falls from 0.86 to 0.27 and G_NS/G_N(0.9Δ) rises from 0.56 to 1.77. Re-scoping I5 to that is flagged for Harsh, not acted on.
- **Next experiment:** only one idea is live (I9), and tomorrow is Sunday, so 12-13 is a FORGE day. It should add up to 2 candidates, with S1 and S2 already covered by I6 and I7. After that, I9's `run_bm_vstar_window.py` (BM v*(θ), E_vHs(θ), window vs Δ; validation against analytic v*/v0 at α < 0.2) is the next EXECUTE step.
- **Environment note:** /sessions on the device VM is full again (0 B free), so the device clone went to /tmp/work. The computation ran in the cloud workspace on a fresh clone, with src unchanged.

## 2026-12-13 (Sun) — FORGE — new candidate → I10
- **Mode decision:** it is Sunday (IST), so today is FORGE. Only I9 is live, because I5 was killed on 12-12. The 12-12 commits never reached GitHub (Cowork 403), so main still showed I5 as running. They were rebased onto main's 7bc89dc, and today's work sits on top of them. The seed list S1–S4 is used up, so one new candidate was forged, not two. That puts the live count at 2 (I9, I10), which meets the ≥ 2 floor; nothing was parked. A second candidate came up, re-scoping I5 to the contact-sign-dependent NbSe2 line shape (12-12). It was not forged, because 12-11 and 12-12 flagged it as Harsh's call.
- **Done:** Stages 1–4 for I10, written to `research/I10-sgs-fp-cavity-contact-tail/FORGE.md`. There were 4 web searches and 2 page fetches, both OK (stored copies, text only): ar5iv arXiv:1501.06817 (Calado 2015) and arXiv:1504.03286 (Ben Shalom 2016). Six further works are cited from search snippets only and are marked as such. No computation was run. The λ ≈ 2.4 nm estimate is back-of-envelope, using an assumed |n_g| of 5×10¹¹ cm⁻².
- **Result:** **I10 is LIVE** (status new). In the src 1/(1+x/λ) tail, the pn junction sits at x = λn_c/|n_g|. That gives a one-parameter law for the FP cavity, L*(n_g) = L − 2λn_c/|n_g|, testable with one λ across device lengths. Calado hand-sets the n-region; Ben Shalom infers L*(V_g) with no model. The closest theory threat (arXiv:2603.01269) has not been read in full yet.
- **Next experiment:** EXECUTE Monday. I9 and I10 are both at 0 days. **I10 goes first**: its day-1 step is cheap (read 2603.01269 in full, then `run_fp_cavity_law.py`), and it has a concrete data target (Ben Shalom Fig. S3a). I9's `run_bm_vstar_window.py` follows.
- **Environment note:** /sessions on the device VM is full again (0 B free), and /tmp/work belongs to another session, so the clone went to a fresh mktemp directory under /tmp. git push from the device VM was refused (Cowork 403). A bundle of the 12-12 commits plus today's, rebased onto 7bc89dc, is in `_to_push/2026-12-13/`.

## 2026-12-14 (Mon) — EXECUTE — I10
- **Mode decision:** it is Monday (IST) and two ideas are live (I9 new, I10 new), so today is EXECUTE. I10 was picked, as planned on 12-13: its day-1 step was unblocked and it has a concrete data target. I9 waits.
- **Done:**
  - Prior-art kill check. arXiv:2603.01269 (Rycerz 2026) was read in full; it uses a gate profile with fixed edges, has no contact doping, no FP and no Calado/Ben Shalom, so it is not a kill. One targeted search turned up only constant-L FP extractions.
  - Calado 2015 was re-fetched for numbers.
  - I10 experiment 1, `run_fp_cavity_law.py` (src imported unchanged). It computes the WKB cavity phase on the src contact level n_c for the src 1/(1+x/λ) tail, an exponential tail and a constant shift. The compared quantity is the Fourier length L_app = dφ/dk_g, against Calado's two MoRe devices.
  - Validation: n_c = 0 gives L_app = L, with deviation 7.8e-14. PASS.
- **Result:** the src tail gives L_app > L for every λ, so it **cannot** reproduce Calado's L_FP < L, and the FORGE law is ruled out on sign alone. An exponential tail fits both lengths with one λ = 85–106 nm (RMS 0.03), close to Echtermeyer's 100–200 nm and 17–21× I1's 5 nm. A constant 100 nm shift also fits Calado's two numbers exactly, so the decision moves to density-resolved data. I10 was re-scoped to the exponential tail, not killed.
- **Next experiment:** digitise Ben Shalom 2016 Supp. Fig. S3a L*(ΔV_g) (Nb, several L). Then fit the exponential tail, the constant shift and the src tail on L_app(n) (AIC, kill clause 2, metric (a)). I9's `run_bm_vstar_window.py` remains the fallback.
- **Environment note:** /sessions on the device VM is full again (0 B free), so the device clone went to /tmp/hwork. The computation ran in the cloud workspace on a fresh clone, with src unchanged.

## 2026-12-15 (Tue) — EXECUTE — I10 → KILLED
- **Mode decision:** it is Tuesday (IST) and two ideas are live (I9 new, I10 running), so today is EXECUTE. I10 was picked: it has the most progress, and its next step (Ben Shalom Fig. S3a) was unblocked.
- **Done:** I10 experiment 2.
  - Ben Shalom 2016 Supp. Fig. S3a was digitised (`benshalom2016_figS3a_digitised.csv`; one Nb device, L ≈ 0.25 µm, 10 points).
    - ar5iv has no HTML for arXiv:1504.03286.
    - Auto mode blocked loading a remote PDF library into the page; that was not retried.
    - The arXiv PDF, which includes the SI, was rendered in the built-in browser's own viewer. The screenshot pixels were digitised with Python, axes calibrated on the ticks.
  - `run_benshalom_bias_cavity.py` (src imported unchanged, Nb n_c = +1.58×10¹³ cm⁻² from the W-rule) fitted four tails to L*(n): src 1/x, exponential, constant shift, and a diagnostic power tail.
  - New: S3a's L* comes from the bias period, and in WKB the bias period reads the pn-to-pn spacing exactly. Validation: numerical dφ/dε vs root-found L_pn, max rel err 2.9e-10. PASS.
- **Result:** with the real L = 0.25 µm, the exponential tail needs λ = 6.6 nm (RMS 0.106). Calado (12-14) needed 85–121 nm on the same Nb n_c, a factor of 13–18. **Kill clause 2 hit, so I10 is KILLED.**
  - The constant shift loses by ΔAIC 244, and the src tail fails again.
  - S3a itself prefers a short tail of λ ≈ 4–7 nm, which agrees with I1's 5 nm.
  - Caveat: the cross-device comparison is across SC (Nb vs MoRe), observable and lab.
- **Next experiment:** only I9 is live (< 2), so the next run is a FORGE day by the mode rule. I9's `run_bm_vstar_window.py` is the standing EXECUTE item after that.
- **Environment note:** /sessions on the device VM is full again (0 B free), so the device clone went to a fresh mktemp directory under /tmp. The device VM has no scipy, so the computation ran in the cloud workspace on a fresh clone, with src unchanged.

## 2026-12-16 (Wed) — FORGE — new candidate → I11
- **Mode decision:** it is Wednesday (IST), but only I9 is live after I10's kill on 12-15 (< 2), so today is FORGE by the mode rule. The seed list S1–S4 is used up (I6, I7, I5/I9, I8). One candidate was forged, not two: the only other one on the table, re-scoping I5 to the NbSe2 contact-sign line shape, stays Harsh's call as flagged on 12-11/12-12. That brings the live count to 2 (I9, I11), so nothing was parked.
- **Done:** Stages 1–4 for I11, written to `research/I11-sgs-selfconsistent-contact-electrostatics/FORGE.md`. There were 4 web searches and 2 page fetches, both OK (stored copies, text only): arXiv:1911.06631 (Chaves 2019) and arXiv:2408.10973 (Zhao 2024). Five further works are cited from search snippets only and are marked as such. No computation was run.
- **Result:** **I11 is LIVE** (status new). It takes up the one test that the 12-15 I10 result said would decide a revival, but without a hand-picked tail family: a gate-screened 2D Poisson + nonlinear Thomas–Fermi profile in each paper's own geometry. The hypothesis is that the gate cut-off of Khomyakov's long-range x^−1 tail plus two-contact overlap at L ≲ d makes the effective tail short at L = 0.25 µm (Ben Shalom) and long at 1–1.5 µm (Calado), from one contact potential per SC. Closest prior art: Khomyakov 2010 (ungated), Chaves 2019 (junction width, not pn position), Zhao 2024 (normal-state dot cavities). None compares with SGS FP cavity lengths. Not killed.
- **Next experiment:** EXECUTE Thursday. I11 goes first: its data are already digitised (I10), and its day-1 step is self-contained. `run_tf_poisson_sgs.py` on the Ben Shalom geometry, with L_pn(n_g) vs S3a and a U_c scan. Validation: no contact step → mid-channel density vs the exact parallel-plate + quantum-capacitance relation. I9's `run_bm_vstar_window.py` waits as the fallback.
- **Environment note:** the device clone went to $HOME/work as the task prescribes. No computation was needed, so there was no scipy/Kwant dependency today.

## 2026-12-17 (Thu) — EXECUTE — I11
- **Mode decision:** it is Thursday (IST) and two ideas are live (I9 new, I11 new), so today is EXECUTE. I11 was picked, as planned on 12-16: its data were already digitised (I10), and its day-1 step was self-contained. I9 waits.
- **Done:** I11 experiment 1, `run_tf_poisson_sgs.py` (src imported unchanged, only for the Nb W-rule level).
  - What it solves: a self-consistent 2D (x, z) Poisson + nonlinear Thomas–Fermi problem in the Ben Shalom 2016 geometry. L = 0.25 µm; edge contacts as Dirichlet walls at U_c; back gate at d = 431 nm (from C_g = 5×10¹⁰ cm⁻²/V, uniform ε_r 3.9). There is no tail-shape parameter.
  - Observable: L_pn vs the digitised S3a. U_c was scanned over 0.02–1.2 V, under two gate-zero conventions: (A) far field, as I10 assumed; (B) the model device's own CNP.
  - Validation: with no contact step, the mid-channel n matches the exact parallel-plate + quantum-capacitance relation, max rel err 1.6e-10. PASS.
- **Result:** under the device-CNP gate zero (B), the solved profile fits S3a with **RMS(L*/L) 0.050 at the src W-rule Nb level and no fitted parameter**.
  - The χ²-best U_c is 0.286 V (0.62× src): AIC 21, against I10's exponential at 179 and its 2-parameter power tail at 31. Metrics (a) and (c) are met.
  - The solved far tail decays as x^−1.9, the gate cut-off of the ungated 1/x tail.
  - Under the far-field zero (A) it fails (RMS ≥ 0.19). At 0.25 µm the contact charge shifts the device CNP by 1.6–2.6 V, so the S3a verdict depends on how Ben Shalom reference ΔV_g, which has not been checked yet.
  - Calado (metrics b, d) has not been run.
- **Next experiment:** (1) read arXiv:1504.03286 for the ΔV_g reference (A vs B). (2) `run_tf_poisson_calado.py`: the same solver in the Calado 2015 geometry (MoRe edge contacts, L 1.0/1.5 µm, C_g/stack from arXiv:1501.06817), with the WKB L_app = dφ/dk_g vs L_FP. This tests metrics (b) and (d) and finishes kill clause 2.
- **Environment note:** the clone went to $HOME/work. scipy was pip-installed in the device VM; the script was developed in the cloud workspace and rerun on the device, with identical numbers.

## 2026-12-19 (Sat) — EXECUTE — I11 → KILLED
- **Mode decision:** Saturday (IST), two ideas live (I9 new, I11 running), so EXECUTE. I11 was picked because it has the most progress and its next step was unblocked. There is no 12-18 entry: no run happened that day.
- **Done:**
  - Read Ben Shalom 2016 (arXiv:1504.03286) for the ΔV_g reference. ΔV_g is counted from the NP, which contact doping shifts negative by a few V, more for shorter devices. That confirms gate zero B, so the 12-17 S3a fit stands.
  - Fixed the Calado geometry: 285 nm SiO2; C_g = 5×10¹⁰ cm⁻²/V read from the Fig. 1 twin axis, the same d as Ben Shalom.
  - I11 experiment 2, `run_tf_poisson_calado.py`: the experiment-1 solver, unchanged, in the Calado A/D geometry. WKB Fourier length dφ/dk_mid is compared with L_FP at the W-rule Mo/Re/Nb levels and the S3a level, plus a U_c scan from 0.05 to 1.5 V. Sensitivity run over d = 150–700 nm.
  - Validation: uniform sheet gives L_app = L, rel err 2.5e-13. PASS.
- **Result:** the self-consistent profile gives L_app ≥ L at every U_c: A 1.50–1.56 µm vs 1.3, D 1.00–1.04 µm vs 0.8. D is off by at least 25 %, so **kill clause 2 is HIT and I11 is KILLED.** The pn points sit only 4–28 nm from the walls, and the gated tail (p ≈ 1.9 < 2) lengthens the Fourier length. What survives: the parameter-free fit to S3a, and the finding that Calado's ≈ 100 nm/side shortening is not edge-contact electrostatics.
- **Next experiment:** only I9 is live (< 2), and tomorrow is Sunday, so 12-20 is FORGE (up to 2 candidates; the seed list is used up). I9's `run_bm_vstar_window.py` is the standing EXECUTE item after that.
- **Environment note:** the clone is in $HOME/work. scipy was pip-installed in the device VM, and everything ran there (14 s).

## 2026-12-20 (Sun) — FORGE — new candidate → I12
- **Mode decision:** it is Sunday (IST), so today is FORGE. Only I9 is live after I11's kill on 12-19, so the < 2 rule also applies. The 12-19 commits never reached GitHub (Cowork 403), so main still showed I11 as running. They were applied from `_to_push/2026-12-19/` (fast-forward onto 184001d), and today's work sits on top of them. The seed list S1–S4 is used up, so one candidate was forged, not two. The live count is now 2 (I9, I12), which meets the ≥ 2 floor; nothing was parked. The I5 NbSe2 line-shape re-scope stays Harsh's call.
- **Done:** Stages 1–4 for I12, written to `research/I12-sgs-supercurrent-pn-asymmetry/FORGE.md`. There were 4 web searches and 1 page fetch (ar5iv arXiv:1612.06895, Nanda 2017; OK, first 100 kB of 223 kB read). Rycerz 2026 had already been read in full on 12-14. Five further works are cited from search snippets and are marked as such. No computation was run.
- **Result:** **I12 is LIVE** (status new). It reuses the one part of I11 that survived: the electrostatically derived Ben Shalom contact profile. That profile fits the normal-state S3a cavity length with no fitted parameter, and Ben Shalom's text confirms its gate zero. I12 feeds it into a short-junction supercurrent calculation, to predict the hole/electron I_c ratio and the hole-side FP period on the same device with nothing refitted. Prior art either hand-sets the contact doping (Nanda: x1, x2) or uses a gate profile with no data comparison (Rycerz: I_cR_N stays 2.1–2.4). Not killed.
- **Next experiment:** EXECUTE Monday, **I12 first**: its day-1 step is self-contained on the committed I11 solver, and it has a concrete data target. `run_ic_short_junction.py`, validation: uniform sheet → eI_cR_N/Δ = 2.44 (Titov–Beenakker). Then digitise Ben Shalom's I_c(ΔV_g) via the 12-15 built-in-browser PDF route. I9's `run_bm_vstar_window.py` follows.
- **Environment note:** the clone went to $HOME/work. No computation was needed today.

## 2026-12-21 (Mon) — EXECUTE — I12
- **Mode decision:** Monday (IST), two ideas live (I9 new, I12 new), so EXECUTE. I12 was picked as planned on 12-20: its day-1 step runs on the committed, validated I11 solver, and it has a concrete data target. I9 waits.
- **Done:** I12 experiment 1, `run_ic_short_junction.py` (I11 solver and src imported unchanged). It takes the exact 2×2 Dirac transfer matrix through I11's self-consistent φ(x) on the Ben Shalom geometry (gate zero B, leads at eU_c), at U_c = 0.464 V (src W-rule Nb) and 0.286 V (S3a-best), feeds it into the Beenakker short-junction I_c and G_N, and sweeps ΔV_g over −20…+20 V. The null model is an abrupt step at the same n_c.
  - Validation: uniform Dirac-point channel → eI_cR_N/Δ = 2.0821 vs 2.08 (Titov–Beenakker 2006). PASS.
  - The first run failed this validation (3.10): evanescent modes with Σκd > 15 lost all their digits. They are now set to T = 0 (T < e⁻³⁰).
- **Result:** with no refit, the model predicts **I_c(−)/I_c(+) = 0.24–0.30** at |ΔV_g| 2.5–15 V, nearly the same at both U_c. The abrupt step predicts 0.79–0.94, so the data will separate the two by 3–4×. I_cR_N is not constant: 2.9–3.0 Δ/e on the n side vs 2.1–2.5 on the p side, against Rycerz's null. The hole-side I_c FP spacing rises from 1.0 to 2.6 V with |ΔV_g|. No metric is decided yet, because the data are not digitised.
- **Next experiment:** digitise Ben Shalom 2016 I_c(ΔV_g) (or I_cR_n/R_n) for the L ≈ 0.25 µm Nb device (arXiv:1504.03286) via the 12-15 built-in-browser PDF route. Compute the measured p/n ratio at the 6 |ΔV_g| and the hole-side FP spacing, then apply metrics (a)–(c) and kill clause 2. Kill clause 3 clock: day 1 of 3 used.
- **Environment note:** the clone went to $HOME/work. scipy was pip-installed in the device VM, and everything ran there (75 s).

## 2026-12-22 (Tue) — EXECUTE — I12
- **Mode decision:** Tuesday (IST), two ideas live (I9 new, I12 running), so EXECUTE. I12 was picked as planned on 12-21: it has the most progress, and its next step (digitising the data) was unblocked. I9 waits.
- **Done:** I12 experiment 2, `compare_benshalom_ic.py`.
  - Opened the Ben Shalom 2016 arXiv PDF in the built-in browser's viewer and saved Figs. 1b, 2b and 2c as lossless 1:1 PNG crops (committed), then digitised them with axes calibrated on the tick labels.
  - Fig. 2b gives I_c(ΔV_g) for the same L = 0.25 µm device (−12…+3 V; the electron side clips above +3 V). Fig. 1b gives R_n(ΔV_g) for the same device. Fig. 2c gives I_cR_n for an L = 0.3 µm device.
  - Compared all three with the 12-21 no-refit prediction (unchanged).
  - Validation: the Fig. 1b ballistic dashes vs the exact h/(4e²N), RMS 1.29 px. PASS.
  - arxiv.org is proxy-blocked from both shells, so the PDF could not be downloaded.
- **Result:** the derived profile gets the same device's normal-state p/n R_n asymmetry within 4–14 % at 6/6 densities (data 3.2–3.6). The abrupt step gives 1.1.
  - **Metric (b) met:** the hole-side I_c FP spacing is 1.3–1.7 V, and the model is within 15 % at 5/5 intervals.
  - **Metric (c) met** on every data set.
  - **Metric (a) undecided:** the two-device composite I_c ratio (0.22–0.24) is within 8–31 % of the model, but the same-device direct ratio at 1–2 V (0.08–0.10) is 3–4× below it.
  - No kill clause hit.
- **Next experiment:** read the Ben Shalom SI for the Fig. 2b temperature and any base-T I_c data on the L 0.25 µm device, to settle direct vs composite. Then the owed targeted novelty search → `NOVELTY-<date>.md`. Kill clause 3 clock: closed (data found).
- **Environment note:** the device clone went to $HOME/work. Digitisation and analysis ran in the cloud workspace on a fresh clone, because the screenshots land there. src and the 12-21 outputs are unchanged. The commits were moved to the device clone as a git bundle and pushed from there.

## 2026-12-23 (Wed) — EXECUTE — I12
- **Mode decision:** Wednesday (IST), two ideas live (I9 new, I12 running), so EXECUTE. I12 was picked as planned on 12-22: it has the most progress, and its next step (the SI read) was unblocked. I9 waits.
- **Done:**
  - Read the full Ben Shalom 2016 text (arXiv:1504.03286v2, 20 pp.) in the built-in browser. The text layer was extracted with pdf.js, because the PDF viewer would not accept clicks or page jumps.
  - I12 experiment 3, `fp_amplitude_ratio.py`. It tests the paper's two untested quantitative statements against the unchanged 12-21 model and the 12-22 digitised data: (i) hole-side I_c and R_n oscillate in antiphase, with the I_c amplitude ≈ 3× the R_n amplitude; (ii) SI contact transmission Tr ≈ 0.82 on the electron side and ≈ 0.3 on the hole side.
  - Validation: synthetic amplitude ratio 3.0006 vs 3. PASS. The absolute-amplitude part of the check, first written at 2 %, is −2.3 % from a common detrend bias. The criterion was narrowed to the ratio, and this is recorded in the RESULT.
  - Wrote the owed `NOVELTY-2026-12-23.md` (3 searches, 1 fetch).
- **Result:**
  - The SI cannot settle the direct-vs-composite split. The Fig. 2b temperature is not stated, and there is no further hole-side I_c for this device.
  - Δ is 1.09 meV, not the 1.5 meV used so far. Ratios are unchanged; the absolute I_c deficit becomes 11–25×.
  - Antiphase is reproduced, and the I_c FP amplitude matches within 6 % (abrupt step −80 %). The I_c/R_n amplitude ratio is 1.5 vs ≈ 3, about 2× low, but the R_n data are at 20 K and the model is at T = 0.
  - Hole-side Tr: model 0.40–0.47 vs SI 0.3 (abrupt step 0.70–0.73).
  - Novelty: not killed. The closest work is Park 2018 (hand-set U, I_c(T) fit). The normal-state R_n asymmetry alone is in the Hannes 2011 class, so the wedge is now the supercurrent.
  - Metric (a) cannot be decided on this paper as written: data cover only 3 of 6 densities. Re-scoping it is Harsh's call.
- **Next experiment:** model R_n at 20 K. Thermally average the energy-resolved transfer-matrix conductance on the same profile, then compare a like-for-like A(I_c)/A(R_n) with the data's 3.85 and the paper's ≈ 3. Validation: the T → 0 limit reproduces the 12-21 R_N.
- **Environment note:** the clone is in $HOME/work. Everything ran in the device VM (numpy only). The PDF text was read in the built-in browser.

## 2026-12-24 (Thu) — EXECUTE — I12
- **Mode decision:** Thursday (IST), two ideas live (I9 new, I12 running), so EXECUTE. I12 was picked as planned on 12-23: it has the most progress, and its next step (the 20 K R_n amplitude) was unblocked. I9 waits.
- **Done:** I12 experiment 4, `thermal_rn_amplitude.py`. It thermally averages the 12-21 energy-resolved transfer-matrix conductance at 20 K, the Fig. 1b temperature, on the same I11 profile (both U_c levels, nothing refitted). It then recomputes the 12-23 hole-side FP amplitude ratio A(I_c)/A(R_n) like for like.
  - Validation: the T = 0.01 K average vs the 12-21 R_N gives max rel err 2.4e-4 against a 1e-4 criterion → **FAIL as written; the criterion was not loosened.** The cause is the 12-21 3001-point k_y quadrature: a 12001-point rerun shows that the 12-21 R_N itself carries noise of up to 3.4e-3. The headline ratio is converged (4.41 → 4.42).
- **Result:** at matched temperature the no-refit model gives **A(I_c)/A(R_n) = 4.41 vs data 3.85 (+15 %; paper "≈ 3")**, and antiphase is kept. The 12-23 "2× low" was the temperature mismatch. The S3a-best U_c overshoots (5.82). The absolute hole-side R_n is still 0.66× the data. Metrics (b), (c) still MET; (a) still Harsh's call; no kill.
- **Next experiment:** read the Amet 2016 SI (MoRe) for a second both-branch I_c(V_g) dataset with known L, and test metric (a) there with no refit. If there is none, the next EXECUTE day goes to I9 (`run_bm_vstar_window.py`).
- **Environment note:** the clone is in $HOME/work. scipy was pip-installed in the device VM, and everything ran there: 60 s on 4 processes, plus 80 s for the k_y check. Background jobs are killed when the shell call ends, so runs must finish inside one call.

## 2026-12-25 (Fri) — EXECUTE — I12
- **Mode decision:** Friday (IST), two ideas live (I9 new, I12 running), so EXECUTE. I12 was picked as planned on 12-24: it has the most progress, and its next step (the Amet 2016 SI) was unblocked. The second dataset was found, so I9 waits again.
- **Done:** I12 experiment 5.
  - Read Amet et al. 2016 (arXiv:1512.09083, main text and SI) via pdf.js in the built-in browser. SI Fig. S2a has I_S(V_G) on both branches for J3 (MoRe, L 0.65 µm, 1.8 K). It was digitised from a scale-4 render, 265 columns, into `amet2016_figS2a_IS_digitised.csv`.
  - The printed tick labels are inconsistent on both axes. x was read as 2 V/tick, and y does not enter any ratio.
  - `amet_j3_ic_ratio.py` runs the unchanged I11 solver and the I12 experiment-1 chain at L 0.65 µm, at the src W-rule Mo and Re levels and two C_g values, with no refit.
  - Validation: uniform sheet at the new C_g, max rel err 1.0e-9. PASS.
- **Result:** the data ratio I_S(−)/I_S(+) is 0.17–0.18. The derived model is high by 1.2–1.3× at the Mo level (**6/6 within 30 %**) and 1.25–1.38× at Re (3/6). The abrupt step is 5× off.
  - Metric (a) is met at the Mo end of the bracket only. (c) is met, and kill 2 is not hit.
  - On MoRe the FP cavity is wrong again: model 0.65 µm vs data 0.49 µm, the same failure as I11's Calado kill. The model CNP shift is also 3–6× too small.
  - The idea is not marked PAPER-READY, because the bracket dependence is Harsh's call.
- **Next experiment:** a pre-declared single MoRe level: the atomic-fraction-weighted W = 4.72 eV for 50/50 wt %. Rerun J3 at that level and report metric (a) there. Then the Nanda 2017 SI novelty read.
- **Environment note:** the clone is in $HOME/work. scipy and matplotlib were pip-installed in the device VM, and everything ran there (≈ 20 s per level). The browser crop PNG could not be committed (no shell route to arxiv, and the base64 was too large to move), so the render recipe is in the CSV header. A pdf.js render in the hidden pane hung with intent 'display' and took the desktop app down once. intent 'print' works.

## 2026-12-26 (Sat) — EXECUTE — I12
- **Mode decision:** Saturday (IST), two ideas live (I9 new, I12 running), so EXECUTE. I12 was picked as planned on 12-25: it has the most progress, and its step (the pre-declared single MoRe level) was unblocked.
- **Done:**
  - I12 experiment 6, `amet_j3_more_level.py`. It ran Amet J3 at the level pre-declared on 12-25: 50/50 wt % MoRe, x_Mo 0.660, W 4.722 eV, U_c 0.3545 V. The 12-25 chain was imported unchanged, nothing was refitted, and the 12-25 files were left untouched.
  - Validation: x_Mo = 1 reproduces the 12-25 Mo sweep exactly (rel err 0). PASS.
  - The owed Nanda 2017 SI read (ar5iv, three WebFetch windows) went into `NOVELTY-2026-12-26.md`.
- **Result:** at the single pre-declared level the p/n I_c ratio comes out 1.21–1.32× the data, 5/6 within 30 %. **Metric (a) is met** (4/6 in the C_g sensitivity run).
  - (b) is met on Nb (Ben Shalom) and missed on MoRe (FP cavity 25 % off). (c) is met on both.
  - Nanda uses a hand-set U_n of 350 meV and a fitted L*, and does not compute I_c(V_g), so the kill is not hit.
  - **I12 → PAPER-READY.** Five caveats for Harsh are listed in RESULT-2026-12-26 §3.
- **Next experiment:** promotion and write-up are Harsh's call. In the loop: the cited-by novelty pass on Hannes 2011, then EXECUTE moves to I9 (`run_bm_vstar_window.py`). Tomorrow is Sunday, so FORGE: with I12 no longer LIVE, only I9 stays LIVE.
- **Environment note:** the clone is in $HOME/work. scipy and matplotlib had to be pip-installed again in the device VM. The runs took ≈ 20 s per sweep. The Nanda SI came via WebFetch of ar5iv, so no browser was needed.

## 2026-12-28 (Mon) — FORGE — new candidate → I13
- **Mode decision:** Monday (IST), but FORGE by the < 2 LIVE rule. I12 became PAPER-READY on 12-26 and so is no longer LIVE, which left only I9. No run happened on Sunday 12-27, so there was no Sunday forge or digest. The seed list is used up, so one candidate was forged, not two. The live count is now 2 (I9, I13). Nothing was parked. I12's promotion and the Hannes 2011 cited-by pass are still waiting for Harsh's call.
- **Done:** Stages 1–4 for I13, written to `research/I13-blg-sgs-anti-klein-contact-ic/FORGE.md`. There were 4 web searches and 2 page fetches: Sharma 2024 html (OK), and the Du 2015 KIT thesis (OK, first 100 kB of 217 kB). Five works are cited from search snippets and are marked as such. No computation was run.
- **Result:** **I13 is LIVE** (status new). It takes the I11 → I12 chain, which met its metrics on monolayer Nb and MoRe data, to Bernal bilayer, where anti-Klein tunnelling at the contact pn junctions should change the p/n I_c ratio. Prior art hand-sets BLG contact doping (Du: n⁰_M from CNP peaks) or has electron-side data only (Sharma). The main risk is data: Du's thesis Figs. 4.13/4.18 are the only both-polarity BLG lead found so far.
- **Next experiment:** EXECUTE 12-29, I13 day 1: `run_blg_pn_transmission.py`, with the 4-band transfer matrix validated on the sharp-step anti-Klein limit (k_y = 0 → T = 0), then the BLG-DOS TF-Poisson profile on Du's geometry. In parallel, read the rest of Du's thesis (offset 100000) for the Ch. 4 supercurrent figures. I9 `run_bm_vstar_window.py` is the standing alternative.
- **Environment note:** the clone went to $HOME/work. No computation was needed today.

## 2026-12-29 (Tue) — EXECUTE — I13
- **Mode decision:** Tuesday (IST), two ideas live (I9 new, I13 new), so EXECUTE. I13 was picked as planned on 12-28: both ideas had 0 days, and I13's first step reuses the validated I11/I12 chain with an exact validation. I9 waits.
- **Done:** I13 experiment 1, `run_blg_pn_transmission.py`.
  - It is a 4-band BLG (γ0, γ1 = 0.381 eV) transmission through piecewise-constant slabs, composed by a Redheffer S-matrix so wide evanescent regions stay stable.
  - The monolayer runs through the same S-matrix code. I12's transfer-matrix product was not reused: it lost digits at k_F w ≈ 50 (0.187 vs the Cheianov–Fal'ko 0.101 on the first run; 0.1008 after the fix).
  - Validation: sharp symmetric step, k_y = 0 → T < 1e-29 at 4 energies (criterion 1e-8). PASS (Katsnelson 2006 anti-Klein).
  - Sweep: symmetric linear pn, |n| 0.5/1/3 ×10¹² cm⁻², w 0–160 nm, BLG vs ML at the same k_F.
- **Result:**
  - Normal incidence stays fully blocked at every width, so smoothing does not open the window FORGE mechanism 1 expected (for layer-symmetric V).
  - The BLG/ML pn conductance is 0.30–0.41 at k_F w ≤ 1.5 and rises to 0.77–0.98 at k_F w ≥ 14. The anti-Klein penalty matters only for short contact tails like I11's (k_F w ≈ 1–3).
  - No metric moved, because no BLG data have been read yet. Kill clause (3): 1 of 3 days used.
- **Next experiment:** data first. Read the rest of Du 2015 thesis Ch. 4 (Figs. 4.13 and 4.18) and digitise any both-polarity I_c or I_cR_n with known L, with the Ti and Al contact levels pre-declared before reading. Then the BLG-DOS TF-Poisson profile on Du's geometry, whose pn width sets the penalty.
- **Environment note:** the clone is in $HOME/work. scipy and matplotlib were pip-installed in the device VM again, and everything ran there (< 1 min). No web access was needed.

## 2026-12-30 (Wed) — EXECUTE — I13
- **Mode decision:** Wednesday (IST), two ideas live (I9 new, I13 running), so EXECUTE. I13 picked: it has the most progress, and kill clause (3) (data within 3 EXECUTE days) was on day 2.
- **Done:** I13 experiment 2.
  - Contact levels were pre-declared and committed before any data were read: Ti 4.33 eV (src W-rule) primary, Al 4.28 eV as a sensitivity only.
  - The rest of the Du 2015 thesis Ch. 4 was read via pdf.js in the built-in browser. The direct PDF URL triggers a download, and curl from the device VM got a proxy 403. Du's I_c covers nnnn/npnn only: there is no pppp value, so nothing hole-side can be digitised.
  - Kraft et al., Nat. Commun. 9, 1722 (2018), Fig. 3c (BLG, Ti/Al, L 950 nm, both branches) was digitised from the PMC image by a canvas pixel scan → `kraft2018_fig3c_Ic_digitised.csv`, `kraft_ic_ratio.py`.
  - Validation: digitised max 1.82 vs printed 1.86 µA (−0.009 dex). PASS.
- **Result:** the measured BLG I_c(h)/I_c(e) is 0.07–0.09 at |ΔV| 1–9.5 V, against the monolayer's 0.17–0.24. That gives BLG/ML 0.31–0.54, in line with the 12-29 sharp-pn anti-Klein penalty (suggestive only). Kill clause (3) is cleared, and no metric has moved yet.
- **Next experiment:** BLG-DOS TF-Poisson profile on Kraft's geometry at Ti 4.33 eV → 4-band transmission → short-junction I_c ratio. Metric (a) vs the Kraft CSV; nulls are the ML chain and an abrupt BLG step.
- **Environment note:** the clone is in $HOME/work; matplotlib was pip-installed in the device VM. KIT PDF text came via in-page fetch plus pdf.js from jsdelivr. No figure image was committed (it could not be moved from the browser to the VM); the source URL and pixel calibration are in the CSV header.

## 2027-01-01 (Fri) — EXECUTE — I13
- **Mode decision:** Friday (IST), two ideas live (I9 new, I13 running), so EXECUTE. I13 picked as planned on 12-30: it has the most progress, and its step (the BLG chain on Kraft's geometry) was unblocked. No run on 12-31, so no entry that day.
- **Done:** I13 experiment 3, `run_blg_kraft_ic_chain.py`.
  - The I11 LongDevice at Kraft's L 950 nm, C_g 4e11 cm⁻²/V (Kraft's own conversion), d 53.9 nm. BLG Thomas–Fermi sheet (low-energy 4-band density). Pre-declared Ti level: src n_c +1.535e13 cm⁻², U_c 0.305 V; Al as sensitivity.
  - Then the I13 exp-1 4-band transmission → I12 short-junction I_c, gate zero B, 0.5 V window mean. Nulls: ML chain and abrupt BLG step. Nothing refitted.
  - Validation: uniform BLG sheet with walls at φ_inf, max rel err 4.5e-9. PASS.
- **Result:** the BLG chain gives I_c(h)/I_c(e) 0.13–0.17 against Kraft's 0.07–0.09, **1.5–1.8× high at 6/6 densities**. Metric (a) is not met (0/6 within 30 %), kill 2 is not hit (0/6 > 2×), and **metric (c) is met** (RMS log 0.21 vs 0.33 abrupt step, 0.51 ML chain). Model CNP shift is 10× too small (−0.03 vs −0.37 V).
- **Next experiment:** add back-gate layer asymmetry u(x) (McCann 2006 single-gate rule, pre-declared before running) to the 4-band transmission and rerun the Ti chain. If still ≥ 1.3× at ≥ 3 densities, I13 stands at (c)-only and the stop/continue call is Harsh's.
- **Environment note:** the clone is in $HOME/work. scipy and matplotlib were pip-installed in the device VM again. Each level ran in ≈ 90 s on 4 processes. No web access was needed.

## 2027-01-02 (Sat) — EXECUTE — I13
- **Mode decision:** Saturday (IST), two ideas live (I9 new, I13 running), so EXECUTE. I13 was picked as planned on 01-01: it has the most progress, and its step (back-gate layer asymmetry) was unblocked.
- **Done:** I13 experiment 4.
  - The u-rule was pre-declared and committed before running (`PREDECLARE-2027-01-02.md`). u(x) is McCann's single-gate Hartree u(n_g(x)), with n_g(x) = C_g(V_g − φ(x)) the local gate-induced density. It is solved numerically in the 4-band H, with ε_r 1 primary and ε_r 2 as a sensitivity.
  - `run_blg_asym_kraft_chain.py` puts ±u/2 on the layers in the 01-01 S-matrix and reruns the Ti chain on Kraft's geometry. Nothing else changed, and nothing was refitted.
  - Validation: the gapped-BLG band edge vs uγ1/(2√(u² + γ1²)), rel err 4.6e-15. PASS.
- **Result:** the no-refit BLG I_c(h)/I_c(e) is 0.07–0.08 against Kraft's 0.07–0.09, **0.81–0.93× at 6/6 densities. Metric (a) is met**, and ε_r 2 also gives 6/6 (1.12–1.23×). (c) is met (RMS log 0.058 vs nulls 0.23 and 0.51). (b) is untestable on Kraft, and no kill is hit.
  - Not marked PAPER-READY, because no novelty memo exists yet.
- **Next experiment:** the I13 novelty memo: a targeted search for bilayer JJ theory with contact doping and gate gaps, the published Du anti-Klein work, and a cited-by pass on Kraft 2018. If it comes back clear, PAPER-READY on (a) + (c) is Harsh's call.
- **Environment note:** the clone is in $HOME/work. scipy and matplotlib were pip-installed in the device VM again. Each sweep took ≈ 75 s on 4 processes, and the u(n) table ≈ 40 s. No web access was needed.
