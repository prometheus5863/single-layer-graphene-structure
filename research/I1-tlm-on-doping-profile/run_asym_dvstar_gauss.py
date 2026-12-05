"""I1, experiment 10 (2026-12-05): p/n asymmetry sweep re-run on the recalibrated contact, against Huard 2008.

Background: the 11-25 sweep (run_asymmetry_sweep.py) used DV = -0.59 eV, lambda = 27 nm and the diffusive TLM term;
it matched Huard's sign (R_odd > 0) but fell 11.7x over 1.2-7e12 cm^-2 where Huard state R_odd saturates.
Since then (12-02, 12-04) the contact step was recalibrated on Malec's +85 V gate zero (DV* = -0.172 eV, consistent
with DFT Au(111)), a Gaussian contact-edge puddle average made the Malec peak testable, and the Malec peak position
picked lambda ~ 5 nm with the ballistic junction. Today's question: with that calibration (no new parameter), what is
dR(|n|) = R_c(+|n|) - R_c(-|n|) and does it have Huard's sign and saturation over 1.2-7e12 cm^-2?

Model (all pieces imported from run_malec_gauss_edge.py / the I6 scripts; src imported, not edited):
  R_c(n_c, n_g) = R_mg TLM ladder(rho_c, 1/sigma(n_c), L_c) + ballistic R_J(n_c, n_g, lambda) [= R_Landauer - R_Sharvin(n_g)]
  n_c0 = n_edge(DV*, n_g0),  n_g0 = +/-|n| measured from the channel CNP (Huard's Vg0).
  Puddles: contact-edge density n_c = n_c0 + d_c and channel density n_g = n_g0 + d_g, with d_c, d_g independent
  N(0, n_puddle) (truncated +/-5 sigma, neutral-point split quadrature from 12-04, 24 nodes each, 576 strips per point).
  Puddles are larger than lambda = 5 nm and much smaller than the contact width, so each (d_c, d_g) pair is a strip
  across the width and strips conduct in PARALLEL: 1/R_c = <1/R_c(n_c, n_g)>. Series average reported as the bracket.
  The edge-only Gaussian with the channel held at n_g0 (the 12-04 rule) is also reported, to show what the channel
  Gaussian changes. rho_c is refitted to Passi -40 V exactly as on 12-04 (L_c = 1 and 10 um; the two cases that passed
  Malec position + height on 12-04).

Validation (exactly ONE, exact limit): graphene is electron-hole symmetric, so with DV = 0 the contact edge density is
odd in n_g, every strip of the +|n| branch maps onto a strip of the -|n| branch, and dR = 0 exactly. Tested through
the full 2D-Gaussian pipeline at |n| = 2e12 cm^-2.

Data: Huard et al., PRB 78, 121402(R) (2008), doi:10.1103/PhysRevB.78.121402, arXiv:0804.2040; text-level only
(huard2008_text_constraints.csv; figures still inaccessible). Huard's contacts are Ti/Au, ours clean Au: shape and
sign test, not a fit.
"""
import os, sys, csv, io, contextlib, multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import e, h
with contextlib.redirect_stdout(io.StringIO()):
    import run_malec_gauss_edge as G          # __main__ guarded: only imports its functions (and re-imports I6)
bj, hh = G.bj, G.hh
DVSTAR, SIG, LAM = G.DV, G.SIG, 5e-9
LCS = (1e-6, 10e-6)
NABS = np.array([0.5, 0.8, 1.2, 1.6, 2, 2.5, 3, 4, 5, 6, 7, 8]) * 1e16      # m^-2
T = []; P = T.append

_mg = {}
def r_mg(rho, nc, Lc):
    k = (rho, float(nc), Lc)
    if k not in _mg: _mg[k] = hh.r_mg_ladder(rho, 1 / bj.sig(nc), Lc) * 1e6
    return _mg[k]

def strips(dv, ng0, chan=True):
    """(n_c, n_g, weight) for all strips at channel density ng0"""
    if chan: gs, wg = G.gauss_nodes(ng0)
    else: gs, wg = np.array([ng0]), np.array([1.0])
    out = []
    for g, w1 in zip(gs, wg):
        cs, wc = G.gauss_nodes(bj.n_edge(dv, g))
        out += [(c, g, w1 * w2) for c, w2 in zip(cs, wc)]
    return out

def rc(dv, ng0, rho, Lc, chan=True):
    S = strips(dv, ng0, chan)
    R = np.array([r_mg(rho, c, Lc) + G.junction_nc("ballistic", c, g, LAM) for c, g, _ in S])
    w = np.array([s[2] for s in S])
    neg = int(np.sum(R <= 0))
    par = np.nan if neg else 1 / np.sum(w / R)
    return par, float(np.sum(w * R)), neg

def prefill(pairs, pool):
    G.prefill(pairs, LAM, pool)

if __name__ == "__main__":
    ctx = mp.get_context("fork")
    with ctx.Pool(2) as pool:
        # ---- validation: DV = 0 -> dR = 0 exactly (e-h symmetry), full 2D pipeline
        nv = 2e16
        pv = [(c, g) for s in (1, -1) for c, g, _ in strips(0.0, s * nv)]
        prefill(pv, pool)
        rho0 = 3e-10
        Rp, _, _ = rc(0.0, nv, rho0, 10e-6); Rm, _, _ = rc(0.0, -nv, rho0, 10e-6)
        rel = abs(Rp - Rm) / Rp
        P(f"VALIDATION e-h symmetry: DV = 0, |n| = 2e12 cm^-2, 576 strips/branch: R_c(+n) = {Rp:.6f}, R_c(-n) = {Rm:.6f} Ohm.um, "
          f"|dR|/R = {rel:.1e} (exact 0; tol 1e-9) -> {'PASS' if rel < 1e-9 else 'FAIL'}")

        # ---- all strips for the sweep (+ the Passi fit points of 12-04)
        pairs = []
        for na in NABS:
            for s in (1, -1):
                pairs += [(c, g) for c, g, _ in strips(DVSTAR, s * na)]
                pairs += [(c, g) for c, g, _ in strips(DVSTAR, s * na, chan=False)]
        for g in (G.NG_PASSI, -G.n_puddle, G.n_puddle):
            pairs += [(c, g) for c in G.gauss_nodes(bj.n_edge(DVSTAR, g))[0]]
        prefill(pairs, pool)

    ng_star = G.CG * (G.VPK - G.V0) / e
    P(f"\nDV* = {DVSTAR:+.4f} eV (12-02), lambda = {LAM*1e9:.0f} nm, ballistic, sigma_n = n_puddle = {SIG*1e-4:.1e} cm^-2; "
      f"n-branch contact edge neutral at n_g* = {ng_star*1e-4:.2e} cm^-2")
    rows = []
    for Lc in LCS:
        rho, rule = G.fit_rho("ballistic", LAM, Lc)
        P(f"\nL_c = {Lc*1e6:g} um, rho_c = {rho*1e4:.3e} Ohm.cm^2 (Passi -40 V fit, {rule}-rule; 12-04 identical model)")
        P("|n| (cm^-2) | n_c0(p) n_c0(n) | R_c p | R_c n | dR 2D-parallel | dR 2D-series | dR edge-only | Huard Eq.3 bound | dR/bound")
        for na in NABS:
            rp, rps, negp = rc(DVSTAR, -na, rho, Lc); rn, rns, negn = rc(DVSTAR, na, rho, Lc)
            ep, _, _ = rc(DVSTAR, -na, rho, Lc, chan=False); en, _, _ = rc(DVSTAR, na, rho, Lc, chan=False)
            bound = 2.06 * h / (4 * e**2) / np.sqrt(na) * 1e6
            d = rn - rp
            r = dict(Lc_um=Lc * 1e6, rho_c_Ohm_cm2=rho * 1e4, n_abs_cm2=na * 1e-4,
                     n_c0_p_cm2=bj.n_edge(DVSTAR, -na) * 1e-4, n_c0_n_cm2=bj.n_edge(DVSTAR, na) * 1e-4,
                     Rc_p=rp, Rc_n=rn, dR_parallel=d, dR_series=rns - rps, dR_edge_only=en - ep,
                     huard_eq3_bound=bound, ratio_dR_bound=d / bound, strips_R_le_0=negp + negn)
            rows.append(r)
            P(f"{na*1e-4:.1e} | {r['n_c0_p_cm2']:+.2e} {r['n_c0_n_cm2']:+.2e} | {rp:8.1f} | {rn:8.1f} | {d:+8.1f} | "
              f"{rns-rps:+8.1f} | {en-ep:+8.1f} | {bound:6.1f} | {d/bound:+6.2f}")
        sel = [r for r in rows if r["Lc_um"] == Lc * 1e6]
        dR = np.array([r["dR_parallel"] for r in sel]); na_ = np.array([r["n_abs_cm2"] for r in sel])
        m = (na_ >= 1.2e12) & (na_ <= 7e12)
        P(f"  H1 sign dR > 0: {int(np.sum(dR > 0))}/{len(dR)} densities; over 1.2-7e12: {int(np.sum(dR[m] > 0))}/{int(m.sum())}"
          + ("" if np.all(dR > 0) else f"; sign change between {na_[np.where(np.diff(np.sign(dR)))[0][0]]:.1e} and "
             f"{na_[np.where(np.diff(np.sign(dR)))[0][0]+1]:.1e} cm^-2" if np.any(np.diff(np.sign(dR))) else ""))
        if np.all(dR[m] > 0):
            fit = np.polyfit(np.log(na_[m]), np.log(dR[m]), 1)
            P(f"  H2 saturation: dR(1.2e12)/dR(7e12) = {dR[m][0]/dR[m][-1]:.2f} (11-25: 11.7); log slope {fit[0]:.2f} (11-25: -1.42; saturation 0)")
        else:
            P(f"  H2 saturation: not applicable (dR changes sign inside 1.2-7e12); dR(1.2e12) = {dR[m][0]:+.0f}, dR(7e12) = {dR[m][-1]:+.0f} Ohm.um")
        P(f"  H3 dR/bound: {np.min(dR/[r['huard_eq3_bound'] for r in sel]):+.2f} ... {np.max(dR/[r['huard_eq3_bound'] for r in sel]):+.2f}")

    old = {round(float(r["n_abs_cm2"]) / 1e11): float(r["dR_n_minus_p"]) for r in csv.DictReader(open(os.path.join(HERE, "asymmetry_sweep_results.csv")))}
    with open(os.path.join(HERE, "asym_dvstar_gauss_results.csv"), "w", newline="") as fh:
        fh.write("# I1 2026-12-05: dR(|n|) = R_c(+|n|) - R_c(-|n|) per contact (Ohm.um), DV* = -0.172 eV, ballistic, lambda 5 nm, 2D Gaussian puddles\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) + ["dR_1125_diffusive_lam27_DV059"]); w.writeheader()
        for r in rows:
            r2 = dict(r); r2["dR_1125_diffusive_lam27_DV059"] = old.get(round(r["n_abs_cm2"] / 1e11), float("nan"))
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r2.items()})
    open(os.path.join(HERE, "asym_dvstar_gauss_transcript.txt"), "w").write("\n".join(T) + "\n")
    print("\n".join(T))

    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for Lc, c in zip(LCS, ("C0", "C2")):
        sel = [r for r in rows if r["Lc_um"] == Lc * 1e6]
        na_ = [r["n_abs_cm2"] for r in sel]
        ax.plot(na_, [r["dR_parallel"] for r in sel], "o-", color=c, label=f"today: ballistic λ 5 nm, DV*, 2D puddles, L_c {Lc*1e6:g} µm")
        ax.plot(na_, [r["dR_edge_only"] for r in sel], ":", color=c, label=f"  same, edge-only puddles")
    sel = [r for r in rows if r["Lc_um"] == LCS[-1] * 1e6]
    ax.plot([r["n_abs_cm2"] for r in sel], [old.get(round(r["n_abs_cm2"] / 1e11)) for r in sel], "s--", color="0.5", ms=3,
            label="11-25: diffusive TLM, λ 27 nm, DV −0.59 eV")
    ax.plot([r["n_abs_cm2"] for r in sel], [r["huard_eq3_bound"] for r in sel], "k--", label="Huard 2008 Eq. 3 sharp p–n bound")
    ax.axhline(0, color="k", lw=0.6)
    ax.axvspan(1.2e12, 7e12, color="C1", alpha=.08, label="Huard: R_odd > 0 and saturated (text)")
    ax.axvline(ng_star * 1e-4, color="C3", ls=":", label=f"n-branch contact neutral, {ng_star*1e-4:.1e}")
    ax.set_xlabel("|n| from channel CNP (cm⁻²)"); ax.set_ylabel("ΔR = R_c(+|n|) − R_c(−|n|)  (Ω·µm per contact)")
    ax.legend(fontsize=6.5)
    ax.set_title("I1 2026-12-05: p/n asymmetry at the Malec-calibrated contact vs Huard 2008 (arXiv:0804.2040)\n"
                 "Huard: Ti/Au, text-level constraints only (figures not digitised)", fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "asym_dvstar_gauss.png"), dpi=150)
