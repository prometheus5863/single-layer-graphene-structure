# I13: back-gate layer-asymmetry rule, pre-declared 2027-01-02 before any model output with u ≠ 0 exists

Written and committed before `run_blg_asym_kraft_chain.py` is run, so the u-rule cannot be tuned against Kraft 2018 Fig. 3c (`kraft_ic_pn_ratio.csv`).

- **Local gate-induced density:** n_g(x) = C_g (V_g − φ(x)) / e. φ(x) is the 2027-01-01 BLG TF-Poisson solution on the Kraft geometry, unchanged (C_g 4×10¹¹ cm⁻²/V, d 53.9 nm, Ti wall U_c 0.3047 V). This is the parallel-plate displacement field below the sheet. No field is assumed above it (single back gate, nothing on top).
- **u(n_g):** McCann's single-gate Hartree model (E. McCann, PRB 74, 161403(R) (2006), [doi:10.1103/PhysRevB.74.161403](https://doi.org/10.1103/PhysRevB.74.161403)), solved numerically in the same 4-band Hamiltonian as the transport (v 10⁶ m/s, γ1 0.381 eV, no γ3), at T = 0. Self-consistency: u = e c0 n_far / (ε0 ε_r), where n_far is the density on the layer away from the gate, from the occupied 4-band states (full-sea polarisation included, k cutoff ħvk = 3 eV, convergence checked). c0 = 0.335 nm.
- **Primary ε_r = 1** (bare interlayer). **Sensitivity only: ε_r = 2.** It is reported beside the primary and never used to claim metric (a).
- **Layers:** the gate-side layer sits at −u/2 and the far layer at +u/2 (electron energy), with u taking the sign of n_g. The leads (BLG at eU_c) carry u(n_g at the wall) = u(C_g(V_g − U_c)).
- **Not included (flagged):** the gap is not fed back into the TF density or the electrostatics, and there is no γ3. The ML and abrupt-step nulls are as on 01-01; the step null gets the same uniform u as its channel.
- **Decision rule (from RESULT-2027-01-01):** if the Ti BLG ratio stays ≥ 1.3× data at ≥ 3 of 6 densities, I13 reports (c)-only progress and the stop/continue call is Harsh's.
