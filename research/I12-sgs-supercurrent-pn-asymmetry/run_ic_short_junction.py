"""I12 experiment 1 (2026-12-21): short-junction critical current of the Ben Shalom 2016
Nb-graphene-Nb device (L = 0.25 um) on I11's self-consistent contact profile, no refit.

Chain (nothing fitted to supercurrent data):
  1. I11 solver (research/I11-.../run_tf_poisson_sgs.py, imported unchanged; src unchanged):
     gate-screened 2D Poisson + nonlinear Thomas-Fermi sheet potential phi(x) between Nb edge
     contacts at U_c, gate zero B (dV_g from the model device CNP, confirmed on 12-19).
     U_c levels fixed by I11: src W-rule Nb 0.4640 V and S3a chi2-best 0.2859 V.
  2. Local kinetic energy eps(x) = e phi(x) (Dirac point to E_F). Piecewise-constant slabs on
     the sheet nodes; exact 2x2 Dirac transfer matrix per slab at each k_y:
        d psi/dx = [[k_y, i k_E], [i k_E, -k_y]] psi,  k_E = eps / (hbar v)
        P(d) = cosh(q d) 1 + sinh(q d)/q M,  q = sqrt(k_y^2 - k_E^2)   (exact, also at eps = 0)
     Leads = graphene at the contact level eps_lead = e U_c (the solver's wall condition).
  3. Beenakker short-junction formula with spin x valley degeneracy 4:
        I(phi) = (e Delta / hbar) sum_n T_n sin phi / sqrt(1 - T_n sin^2(phi/2)),  I_c = max_phi
        G_N = (4 e^2 / h) sum_n T_n,  sum_n -> (W / pi) int_0^{k_lead} dk_y
     so e I_c R_N / Delta = (pi / 2) S_I / S_T  (= pi for all T = 1).
  4. Null model (FORGE metric c): hand-set abrupt step, leads at the same U_c, channel uniform
     at the parallel-plate + quantum-capacitance level for the same dV_g.

ONE validation: uniform channel at the Dirac point, leads doped to k_lead L = 2000
(Titov & Beenakker, PRB 74, 041401(R) (2006), doi:10.1103/PhysRevB.74.041401):
e I_c R_N / Delta = 2.08 at the Dirac point (threshold 1 %).

Outputs next to this file: ic_validation.csv, ic_sweep.csv, ic_pn_ratio.csv, ic_fp_peaks.csv,
ic_short_junction.png, run_ic_short_junction.log (stdout)
"""
import csv, os, sys
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "I11-sgs-selfconsistent-contact-electrostatics"))
import run_tf_poisson_sgs as tf  # noqa: E402  (I11 solver, unchanged; imports src unchanged)

E, HBAR, VF, UM, NM, CM2 = tf.E, tf.HBAR, tf.VF, tf.UM, tf.NM, tf.CM2
H = 2 * np.pi * HBAR
HBV = HBAR * VF
DELTA_NB = 1.5e-3 * E          # J; only sets absolute I_c, not ratios
U_BEST_S3A = 0.2859            # V, I11 12-17 chi2-best (gate zero B)
PHIS = np.linspace(1e-4, np.pi - 1e-6, 1500)
trap = getattr(np, "trapezoid", None) or np.trapz


def transmission(eps, widths, eps_lead, ky):
    """|t|^2 through piecewise-constant slabs (eps in J, widths in m) between two leads at eps_lead > 0."""
    ky = np.asarray(ky, float)
    # modes whose integrated decay sum_j Re(q_j) d_j exceeds 15 have T < ~e^-30: set T = 0 and
    # keep them out of the product (beyond ~e^15 growth the 2x2 solve loses all digits and returns spurious T ~ 1; WKB bound T <= ~exp(-2 int kappa dx))
    kap = sum(np.real(np.sqrt(ky.astype(complex) ** 2 - (e_j / HBV) ** 2)) * d for e_j, d in zip(eps, widths))
    dead = kap > 15.0
    ky_all, ky = ky, ky[~dead]
    nk = len(ky)
    P = np.tile(np.eye(2, dtype=complex), (nk, 1, 1))
    for e_j, d in zip(eps, widths):
        kE = e_j / HBV
        q = np.sqrt(ky.astype(complex) ** 2 - kE ** 2)
        c = np.cosh(q * d)
        s = np.where(np.abs(q) * d < 1e-12, d, np.sinh(q * d) / np.where(q == 0, 1, q))
        M = np.empty((nk, 2, 2), complex)
        M[:, 0, 0] = c + s * ky
        M[:, 0, 1] = s * 1j * kE
        M[:, 1, 0] = s * 1j * kE
        M[:, 1, 1] = c - s * ky
        P = M @ P
    kL = eps_lead / HBV
    kx = np.sqrt(np.maximum(kL ** 2 - ky ** 2, 0.0))
    up = np.stack([np.full(nk, 1j * kL), 1j * kx - ky], axis=1)
    um = np.stack([np.full(nk, 1j * kL), -1j * kx - ky], axis=1)
    Pup = np.einsum("kij,kj->ki", P, up)
    Pum = np.einsum("kij,kj->ki", P, um)
    A = np.empty((nk, 2, 2), complex)
    A[:, :, 0] = up
    A[:, :, 1] = -Pum
    sol = np.linalg.solve(A, Pup[..., None])[..., 0]
    T = np.zeros(len(ky_all))
    T[~dead] = np.clip(np.abs(sol[:, 0]) ** 2, 0.0, 1.0 - 1e-14)
    return T


def josephson(T, ky):
    """returns S_I = max_phi int T sin/sqrt(..) dky, S_T = int T dky, and e Ic RN / Delta."""
    SI = 0.0
    for ph in np.array_split(PHIS, max(1, len(PHIS) * len(ky) // 2_000_000)):
        s = np.sin(ph)[:, None]
        s2 = np.sin(ph / 2)[:, None] ** 2
        SI = max(SI, float(np.max(trap(T[None, :] * s / np.sqrt(1 - T[None, :] * s2), ky, axis=1))))
    ST = float(trap(T, ky))
    return SI, ST, (np.pi / 2) * SI / ST


def per_width(SI, ST):
    """I_c per um width (A/um) and R_N * W (Ohm um)."""
    Ic = (E * DELTA_NB / HBAR) * SI / np.pi * UM
    G = (4 * E ** 2 / H) * ST / np.pi * UM
    return Ic, 1.0 / G


def slabs(dev):
    edges = np.concatenate([[0.0], 0.5 * (dev.xs[:-1] + dev.xs[1:]), [dev.L]])
    return np.diff(edges)


def main():
    out = []
    # ---------------- validation: uniform Dirac-point channel, heavily doped leads
    L = tf.L_LITH
    kL = 2000.0 / L
    ky = np.linspace(0, kL, 40001)
    val = []
    for name, eps0, ref in (("Dirac point", 0.0, 2.08),):
        T = transmission([eps0], [L], kL * HBV, ky)
        SI, ST, r = josephson(T, ky)
        val.append(dict(case=name, channel_kF_L=eps0 / HBV * L, lead_k_L=kL * L, eIcRN_over_Delta=r, reference=ref, rel_err=abs(r / ref - 1)))
    # secondary (not the validation): high channel doping, Titov-Beenakker limit 2.44
    for kFL in (50.0, 200.0):
        T = transmission([kFL / L * HBV], [L], kL * HBV, ky)
        SI, ST, r = josephson(T, ky)
        print(f"  check (not validation): uniform channel k_F L = {kFL:.0f}: e Ic RN/Delta = {r:.3f} (Titov-Beenakker high-doping limit 2.44)")
    v = val[0]
    print(f"VALIDATION uniform Dirac-point channel, k_lead L = 2000: e Ic RN / Delta = {v['eIcRN_over_Delta']:.4f} vs 2.08 "
          f"(Titov & Beenakker 2006), rel err {v['rel_err']:.2e} -> {'PASS' if v['rel_err'] < 1e-2 else 'FAIL'}")
    with open(os.path.join(HERE, "ic_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)

    # ---------------- device
    dev = tf.Device(tf.L_LITH, tf.D_GATE)
    widths = slabs(dev)
    n_c_nb = float(tf.cdm.contact_edge_carrier_density(tf.W_NB))
    U_nb = np.sqrt(n_c_nb / tf.KTF)
    print(f"grid: {dev.nsheet} sheet nodes / slabs, sum of slab widths {widths.sum()/UM:.6f} um")

    def device_cnp(Uc):
        g = lambda Vg: dev.mid_density(dev.solve(Vg, Uc)[1])
        return brentq(g, -40.0, 0.0, xtol=1e-6)

    dVs = np.round(np.arange(-20.0, 20.0001, 0.1), 4)
    rows = []
    models = (("derived_srcNb", U_nb), ("derived_S3abest", U_BEST_S3A))
    for tag, Uc in models:
        off = device_cnp(Uc)
        eps_lead = E * Uc
        ky = np.linspace(0, eps_lead / HBV, 3001)
        print(f"model {tag}: U_c = {Uc:.4f} V, device CNP {off:.3f} V, k_lead L = {eps_lead/HBV*dev.L:.1f}")
        phi0 = None
        for dv in dVs:
            phi, n = dev.solve(dv + off, Uc, phi0)
            phi0 = phi
            T = transmission(E * phi, widths, eps_lead, ky)
            SI, ST, r = josephson(T, ky)
            Ic, RNW = per_width(SI, ST)
            # abrupt-step null on the same U_c: channel uniform at the parallel-plate level
            p_inf = tf.phi_inf(dv)
            Ts = transmission([E * p_inf], [dev.L], eps_lead, ky)
            SIs, STs, rs = josephson(Ts, ky)
            Ics, RNWs = per_width(SIs, STs)
            rows.append(dict(model=tag, U_c_V=Uc, dVg_V=dv, n_mid_cm2=dev.mid_density(n) / CM2, L_pn_um=dev.L_pn(n) / UM,
                             Ic_uA_per_um=Ic * 1e6, RN_W_Ohm_um=RNW, eIcRN_over_Delta=r,
                             step_Ic_uA_per_um=Ics * 1e6, step_RN_W_Ohm_um=RNWs, step_eIcRN_over_Delta=rs))
    with open(os.path.join(HERE, "ic_sweep.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---------------- p/n ratios at 6 densities, and hole-side FP peaks
    ratio_rows, peak_rows = [], []
    for tag, Uc in models:
        R = [r for r in rows if r["model"] == tag]
        dv = np.array([r["dVg_V"] for r in R])
        Ic = np.array([r["Ic_uA_per_um"] for r in R]); G = 1 / np.array([r["RN_W_Ohm_um"] for r in R])
        Ics = np.array([r["step_Ic_uA_per_um"] for r in R]); Gs = 1 / np.array([r["step_RN_W_Ohm_um"] for r in R])
        rr = np.array([r["eIcRN_over_Delta"] for r in R])
        # smooth over the FP oscillation (1 V running mean) for the ratio, and the raw value
        k = 10
        sm = lambda y: np.convolve(y, np.ones(2 * k + 1) / (2 * k + 1), mode="same")
        for a in (2.5, 5.0, 7.5, 10.0, 12.5, 15.0):
            ip, im = int(np.argmin(abs(dv - a))), int(np.argmin(abs(dv + a)))
            ratio_rows.append(dict(model=tag, abs_dVg_V=a, n_plus_cm2=R[ip]["n_mid_cm2"], n_minus_cm2=R[im]["n_mid_cm2"],
                                   Ic_ratio_raw=Ic[im] / Ic[ip], Ic_ratio_smoothed=sm(Ic)[im] / sm(Ic)[ip],
                                   GN_ratio_smoothed=sm(G)[im] / sm(G)[ip],
                                   step_Ic_ratio_smoothed=sm(Ics)[im] / sm(Ics)[ip], step_GN_ratio_smoothed=sm(Gs)[im] / sm(Gs)[ip],
                                   eIcRN_plus=rr[ip], eIcRN_minus=rr[im]))
            print("  {model}: |dVg|={abs_dVg_V:4.1f} V  Ic(-)/Ic(+) raw {Ic_ratio_raw:.3f} smooth {Ic_ratio_smoothed:.3f} | GN ratio {GN_ratio_smoothed:.3f} | "
                  "abrupt-step Ic ratio {step_Ic_ratio_smoothed:.3f} | eIcRN/D +{eIcRN_plus:.2f} -{eIcRN_minus:.2f}".format(**ratio_rows[-1]))
        hole = dv < -1.0
        y = Ic[hole]; x = dv[hole]
        pk = [i for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] >= y[i + 1]]
        xp = x[pk]
        for i, xv in enumerate(xp):
            peak_rows.append(dict(model=tag, peak_dVg_V=xv, spacing_to_next_V=(xp[i + 1] - xv) if i + 1 < len(xp) else np.nan))
        sp_ = np.diff(xp)
        print(f"  {tag}: {len(xp)} hole-side I_c maxima for dV_g in [-20,-1] V; spacing {np.round(sp_, 2).tolist()} V")
        el = dv > 1.0
        mod_h = (np.max(y) - np.min(y)) / np.mean(y)
        print(f"  {tag}: hole-side I_c peak-to-peak / mean = {mod_h:.3f}; electron side = {(np.ptp(Ic[el]))/np.mean(Ic[el]):.3f}")
    with open(os.path.join(HERE, "ic_pn_ratio.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ratio_rows[0])); w.writeheader(); w.writerows(ratio_rows)
    with open(os.path.join(HERE, "ic_fp_peaks.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(peak_rows[0])); w.writeheader(); w.writerows(peak_rows)

    # ---------------- figure
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    for (tag, Uc), col in zip(models, ("C0", "C2")):
        R = [r for r in rows if r["model"] == tag]
        dv = [r["dVg_V"] for r in R]
        ax[0].plot(dv, [r["Ic_uA_per_um"] for r in R], color=col, lw=1, label=f"derived profile, U_c = {Uc:.3f} V")
        ax[0].plot(dv, [r["step_Ic_uA_per_um"] for r in R], "--", color=col, lw=0.8, label=f"abrupt step, U_c = {Uc:.3f} V")
        ax[1].plot(dv, [r["eIcRN_over_Delta"] for r in R], color=col, lw=1, label=f"derived, U_c = {Uc:.3f} V")
        RR = [r for r in ratio_rows if r["model"] == tag]
        ax[2].plot([r["abs_dVg_V"] for r in RR], [r["Ic_ratio_smoothed"] for r in RR], "-o", color=col, ms=3, label=f"derived I_c(−)/I_c(+), {Uc:.3f} V")
        ax[2].plot([r["abs_dVg_V"] for r in RR], [r["step_Ic_ratio_smoothed"] for r in RR], "--s", color=col, ms=3, mfc="none", label=f"abrupt step, {Uc:.3f} V")
    ax[0].set_xlabel("ΔV_g (V, from device CNP)"); ax[0].set_ylabel(f"I_c / W (µA/µm), Δ = {DELTA_NB/E*1e3:.1f} meV"); ax[0].legend(fontsize=7)
    ax[0].set_title("short-junction I_c, Ben Shalom geometry L = 0.25 µm")
    ax[1].axhline(2.44, color="k", lw=0.5, ls=":"); ax[1].axhline(2.08, color="k", lw=0.5, ls=":")
    ax[1].set_xlabel("ΔV_g (V)"); ax[1].set_ylabel("e I_c R_N / Δ"); ax[1].legend(fontsize=7)
    ax[2].set_xlabel("|ΔV_g| (V)"); ax[2].set_ylabel("I_c(−|ΔV|) / I_c(+|ΔV|) (1 V running mean)"); ax[2].legend(fontsize=7)
    ax[2].set_title("p/n ratio (data comparison pending digitisation)")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "ic_short_junction.png"), dpi=150)


if __name__ == "__main__":
    main()
