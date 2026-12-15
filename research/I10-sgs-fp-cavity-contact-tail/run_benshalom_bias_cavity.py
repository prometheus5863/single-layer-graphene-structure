"""I10 experiment 2 (2026-12-15): contact-tail laws vs the density-resolved FP cavity
length of Ben Shalom et al. 2016 (Nb, L ~= 0.25 um), Supplementary Fig. S3a.

Which length does S3a measure?
------------------------------
Ben Shalom read L* from the period of the resistance oscillations along the BIAS
axis, eps_0 = h v_F / 2L*.  In WKB the hole-cavity phase at energy eps above E_F is
    phi(eps) = int_{x1(eps)}^{x2(eps)} [k_h(x) - eps/(hbar v)] dx,  k_h = sqrt(pi |n(x)|)
(linear Dirac dispersion: every local wavevector shifts by the same eps/hbar v).
The turning points carry k = 0, so their motion adds nothing and
    d phi / d(eps/hbar v) = -(x2 - x1) = -L_pn     exactly,
i.e. the bias-period length is the geometric pn-to-pn spacing L_pn = L - 2 x_pn,
NOT the gate Fourier length dphi/dk_g that Calado's analysis reads (12-14 experiment).
So S3a tests the FORGE closed form L* = L - 2 x_pn(n_g) directly.

Models (p branch, n_g = -C_g |dV_g|, C_g = 5e10 cm^-2/V from the S3 caption):
  n(x) = n_g + (n_c - n_g) [f(x) + f(L - x)],  pn point where n(x) = 0
  src  : f = 1/(1 + x/lambda)   (src doping_profile, imported unchanged)
  exp  : f = exp(-x/lambda)
  const: L* = L - 2 delta        (no density dependence)
  pow  : f = (1 + x/lambda)^-p    (diagnostic only: which decay exponent the data need;
         L fixed, lambda and p fitted, k = 2)
n_c = src contact_edge_carrier_density(W_Nb = 4.30 eV), not fitted (same as 12-14).
Fits: (i) L fixed at the lithographic 0.25 um, one parameter (lambda or delta);
      (ii) L free as well (two parameters), as a sensitivity check on "L ~= 0.25".
Weights: sigma_i = max(printed half error bar, 0.005 um) (0.005 um where no bar is
printed: ~2.5x the digitisation error).  AIC = chi^2 + 2k.

ONE validation: on the src profile, the numerical bias derivative of phi(eps)
must equal the root-found pn spacing L_pn (the exact identity above).

Outputs next to this file: bias_validation.csv, benshalom_fit.csv,
benshalom_model_curves.csv, benshalom_bias_cavity.png
"""
import csv, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar, minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import graphene_contact_doping_model as cdm  # noqa: E402  (src, unchanged)

UM, NM, CM2 = 1e-6, 1e-9, 1e4
CG = 5e10 * CM2          # m^-2 per V (Ben Shalom S3 caption)
L_LITH = 0.25 * UM
W_NB = 4.30              # eV, Michaelson 1977 (as I5 / 12-14)


def f_src(x, lam):
    return cdm.doping_profile(x * cdm.lambda_decay / lam, 1.0, 0.0)


def f_exp(x, lam):
    return np.exp(-x / lam)


TAILS = {"src": f_src, "exp": f_exp}
P_POW = [2.0]  # exponent of the diagnostic power tail, set by the fit


def f_pow(x, lam):
    return (1.0 + x / lam) ** (-P_POW[0])


TAILS["pow"] = f_pow


def density(x, n_g, n_c, lam, L, tail):
    f = TAILS[tail]
    return n_g + (n_c - n_g) * (f(x, lam) + f(L - x, lam))


def x_pn(n_g, n_c, lam, L, tail):
    g = lambda x: density(x, n_g, n_c, lam, L, tail)
    if g(L / 2) >= 0:
        return np.nan           # cavity closed
    return brentq(g, 0.0, L / 2, xtol=1e-16, rtol=1e-14)


def L_pn(n_g, n_c, lam, L, tail):
    xp = x_pn(n_g, n_c, lam, L, tail)
    return L - 2 * xp if np.isfinite(xp) else 0.0


def phase_eps(q, n_g, n_c, lam, L, tail):
    """phi at energy eps = hbar v q above E_F (holes): int (s(x) - q) where s > q."""
    g = lambda x: density(x, n_g, n_c, lam, L, tail)
    s = lambda x: -np.sign(g(x)) * np.sqrt(np.pi * abs(g(x)))   # signed hole wavevector
    x1 = brentq(lambda x: s(x) - q, 0.0, L / 2, xtol=1e-16, rtol=1e-14)
    return 2 * quad(lambda x: s(x) - q, x1, L / 2, limit=400, epsabs=1e-14, epsrel=1e-12)[0]


def model(dV, p, tail, n_c):
    lam, L = p
    if tail == "const":
        return np.full_like(dV, L - 2 * lam)
    return np.array([L_pn(-CG * abs(v), n_c, lam, L, tail) for v in dV])


def load():
    rows = [r for r in csv.reader(open(os.path.join(HERE, "benshalom2016_figS3a_digitised.csv"))) if r and not r[0].startswith("#")]
    rows = rows[1:]
    dV = np.array([float(r[0]) for r in rows])
    Ls = np.array([float(r[1]) for r in rows]) * UM
    sig = np.array([max(float(r[2]) if r[2] else 0.0, 0.005) for r in rows]) * UM
    return dV, Ls, sig


def main():
    n_c = float(cdm.contact_edge_carrier_density(W_NB))
    print(f"n_c(Nb, W={W_NB} eV) = {n_c / CM2:+.3e} cm^-2 (src, unchanged)")
    dV, Ls, sig = load()

    # ---- validation: bias-period identity d phi/dq = -L_pn on the src profile
    val = []
    for lam in (0.1 * NM, 0.2 * NM):   # src tail: cavity open only for lambda << L |n_g|/n_c
        for v in (-1.3, -6.7):
            n_g = -CG * abs(v); h = 1e-4 * np.sqrt(np.pi * abs(n_g))
            dphi = (phase_eps(h, n_g, n_c, lam, L_LITH, "src") - phase_eps(-h, n_g, n_c, lam, L_LITH, "src")) / (2 * h)
            Lp = L_pn(n_g, n_c, lam, L_LITH, "src")
            val.append(dict(lam_nm=lam / NM, dVg=v, minus_dphi_dq_um=-dphi / UM, L_pn_um=Lp / UM, rel_err=abs(-dphi / Lp - 1)))
    vmax = max(r["rel_err"] for r in val)
    print(f"VALIDATION -dphi/d(eps/hbar v) vs L_pn: max rel err {vmax:.2e} -> {'PASS' if vmax < 1e-4 else 'FAIL'}")
    with open(os.path.join(HERE, "bias_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)

    chi2 = lambda p, tail: float(np.sum(((model(dV, p, tail, n_c) - Ls) / sig) ** 2))
    fits = []
    for tail in ("src", "exp", "const"):
        # (i) L fixed
        if tail == "const":
            r = minimize_scalar(lambda d: chi2((d, L_LITH), tail), bounds=(0, 0.12 * UM), method="bounded", options={"xatol": 1e-13})
        else:
            r = minimize_scalar(lambda ll: chi2((np.exp(ll), L_LITH), tail), bounds=(np.log(0.01 * NM), np.log(500 * NM)),
                                method="bounded", options={"xatol": 1e-6})
            r.x = np.exp(r.x)
        p1 = (r.x, L_LITH)
        # (ii) L free
        if tail == "const":
            p2 = (0.5 * (L_LITH - np.average(Ls, weights=sig ** -2)), L_LITH)  # degenerate: only L-2d is set
            k2 = 1
        else:
            best = None
            for l0 in (0.3, 1, 3, 10, 30, 100):
                rr = minimize(lambda q: chi2((np.exp(q[0]) * NM, q[1] * UM), tail), x0=[np.log(l0), 0.25], method="Nelder-Mead",
                              options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 4000})
                if best is None or rr.fun < best.fun:
                    best = rr
            p2 = (np.exp(best.x[0]) * NM, best.x[1] * UM); k2 = 2
        for label, p, k in (("L fixed 0.25 um", p1, 1), ("L free", p2, k2)):
            m = model(dV, p, tail, n_c)
            c2 = chi2(p, tail)
            fits.append(dict(tail=tail, fit=label, k=k, lam_or_delta_nm=p[0] / NM, L_um=p[1] / UM, chi2=c2, AIC=c2 + 2 * k,
                             rms_Lstar_over_L=float(np.sqrt(np.mean(((m - Ls) / p[1]) ** 2)))))
    # ---- diagnostic power tail, L fixed: fit (lambda, p)
    def chi2_pow(q):
        P_POW[0] = q[1]
        return chi2((np.exp(q[0]) * NM, L_LITH), "pow")
    best = None
    for l0 in (0.1, 1, 10, 100):
        for p0 in (1.5, 2.5, 4):
            rr = minimize(chi2_pow, x0=[np.log(l0), p0], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 4000})
            if np.isfinite(rr.fun) and (best is None or rr.fun < best.fun):
                best = rr
    P_POW[0] = best.x[1]; ppow = (np.exp(best.x[0]) * NM, L_LITH)
    m = model(dV, ppow, "pow", n_c)
    fits.append(dict(tail="pow", fit=f"L fixed, p={best.x[1]:.3f}", k=2, lam_or_delta_nm=ppow[0] / NM, L_um=L_LITH / UM,
                     chi2=best.fun, AIC=best.fun + 4, rms_Lstar_over_L=float(np.sqrt(np.mean(((m - Ls) / L_LITH) ** 2)))))
    for f in fits:
        print("{tail:5s} {fit:15s} k={k} lam/delta={lam_or_delta_nm:9.3f} nm L={L_um:.4f} um chi2={chi2:9.2f} AIC={AIC:9.2f} RMS(L*/L)={rms_Lstar_over_L:.4f}".format(**f))
    with open(os.path.join(HERE, "benshalom_fit.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fits[0])); w.writeheader(); w.writerows(fits)

    # ---- curves + figure; also the 12-14 Calado-picked exponential lambda (85 nm) as a no-refit overlay
    vv = np.linspace(-15, -0.2, 149)
    curves = {"dVg_V": vv}
    for f in fits:
        if f["tail"] == "pow":
            P_POW[0] = float(f["fit"].split("p=")[1])
        curves[f"{f['tail']}|{f['fit']}"] = model(vv, (f["lam_or_delta_nm"] * NM, f["L_um"] * UM), f["tail"], n_c) / UM
    curves["exp|Calado 12-14 lambda 85 nm, L 0.25"] = model(vv, (85 * NM, L_LITH), "exp", n_c) / UM
    with open(os.path.join(HERE, "benshalom_model_curves.csv"), "w", newline="") as fh:
        w = csv.writer(fh); keys = list(curves); w.writerow(keys)
        for i in range(len(vv)):
            w.writerow([f"{curves[k][i]:.6g}" for k in keys])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for a, which in zip(ax, ("L fixed 0.25 um", "L free")):
        a.errorbar(dV, Ls / UM, yerr=np.where(sig > 0.0051 * UM, sig, 0) / UM, fmt="s", mfc="none", color="crimson",
                   label="Ben Shalom 2016 Fig. S3a (digitised)")
        sel = [f for f in fits if f["fit"] == which or (which == "L fixed 0.25 um" and f["tail"] == "pow")]
        for f, col in zip(sel, ("C0", "C2", "0.4", "C4")):
            a.plot(vv, curves[f"{f['tail']}|{f['fit']}"], color=col,
                   label=f"{f['tail']}: {'λ' if f['tail'] != 'const' else 'δ'}={f['lam_or_delta_nm']:.2g} nm, L={f['L_um']:.3f} µm, AIC {f['AIC']:.1f}")
        if which == "L fixed 0.25 um":
            a.plot(vv, curves["exp|Calado 12-14 lambda 85 nm, L 0.25"], "C2--", lw=1, label="exp, λ=85 nm (Calado, 12-14; no refit)")
        a.set_xlabel("ΔV_g (V)"); a.set_ylabel("L* = pn spacing (µm)"); a.set_title(which); a.set_ylim(0, 0.27); a.legend(fontsize=7)
    fig.suptitle(f"I10 exp 2: bias-period cavity length vs contact tail, Nb n_c = {n_c / CM2:.2e} cm⁻² (src W-rule)")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "benshalom_bias_cavity.png"), dpi=130)


if __name__ == "__main__":
    main()
