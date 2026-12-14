"""I10 experiment 1 (2026-12-14): which contact-tail law gives the Fabry-Perot
cavity length that a Fourier/period analysis of a graphene S-G-S junction reads?

Physics
-------
Each superconducting contact n-dopes the graphene next to it; the doping relaxes
toward the gate-set channel density n_g (< 0, p branch) as
    n(x) = n_g + (n_c - n_g) * F(x),   F(x) = f(x) + f(L - x)
with f the single-contact tail.  Between the two pn points the hole cavity carries
the semiclassical (WKB) round-trip phase
    phi(k_g) = 2 * int_{x_pn}^{L/2} k(x) dx,   k(x) = sqrt(pi |n(x)|),  k_g = sqrt(pi|n_g|).
Experiments (Calado 2015, Ben Shalom 2016) read the cavity length from the
oscillation period in k_F, i.e. the *local period length*
    L_app(k_g) = d phi / d k_g      (Fourier length),
not from the position of the pn points, L* = L - 2 x_pn.  For a power-law tail
f ~ (lambda/x)^p the hard-wall estimate gives L_app = L - 2 x_pn (1 - 2/p): a
p = 1 tail (the src tail) makes the Fourier length LONGER than L even though the
cavity is shorter.  This script does the WKB integral exactly for three tails:
  src  : f = 1/(1 + x/lambda)  (src/graphene_contact_doping_model.doping_profile,
         imported unchanged and used for n(x))
  exp  : f = exp(-x/lambda)
  const: hard-wall shift, L_app = L - 2*delta for all n (no microscopic tail)

Contact level n_c is NOT fitted: src contact_edge_carrier_density(W) (unchanged)
with stated work functions: Nb 4.30 eV (Michaelson 1977, as I5), Mo 4.60 eV and
Re 4.96 eV (Michaelson 1977, J. Appl. Phys. 48, 4729; polycrystalline) bracket
MoRe.  Calado's devices are MoRe.

Data (text values, Calado et al., Nat. Nano. 10, 761 (2015), arXiv:1501.06817):
  device A: L = 1.5 um, Fourier L_FP = 1.3 um, mode fit n_m = -121 -> k = 121 pi / 1.3 um
  device D: L = 1.0 um, L_FP = 0.8 um,         n_m = -56  -> k = 56 pi / 0.8 um
For each tail and n_c, lambda is solved so that L_app(k_g) = L_FP for each device
separately; success metric (a)/(b) logic: one shared lambda (within 3x) across
the two lengths, and within 2x of I1's 5 nm or the src default 250 nm.

ONE validation: n_c -> 0 (uniform cavity, n(x) = n_g everywhere) must give
phi = k_g L and L_app = L exactly (closed form, no pn points).

Outputs (next to this file): fp_validation.csv, fp_lapp_vs_lambda.csv,
fp_calado_fit.csv, fp_calado_shared.csv, fp_cavity_law.png
"""
import csv, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import graphene_contact_doping_model as cdm  # noqa: E402  (src, unchanged)

UM = 1e-6
NM = 1e-9
CM2 = 1e4  # m^-2 per cm^-2

WF = [("Nb", 4.30), ("Mo (MoRe low)", 4.60), ("Re (MoRe high)", 4.96)]
CALADO = [  # name, L, L_FP, k_g (m^-1)
    ("A", 1.5 * UM, 1.3 * UM, 121 * np.pi / (1.3 * UM)),
    ("D", 1.0 * UM, 0.8 * UM, 56 * np.pi / (0.8 * UM)),
]


def f_src(x, lam):
    # src doping_profile(x, 1, 0) = 1/(1 + x/lambda_decay); its lambda is a module
    # constant, so rescale x to evaluate the same function at any lambda.
    return cdm.doping_profile(x * cdm.lambda_decay / lam, 1.0, 0.0)


def f_exp(x, lam):
    return np.exp(-x / lam)


TAILS = {"src": f_src, "exp": f_exp}


def phase(kg, L, n_c, lam, tail):
    """WKB round-trip phase of the hole cavity, symmetric two-contact profile."""
    n_g = -kg ** 2 / np.pi                    # p branch
    if n_c == 0.0:
        return 2 * quad(lambda x: kg, 0, L / 2)[0]
    f = TAILS[tail]
    F = lambda x: f(x, lam) + f(L - x, lam)
    n = lambda x: n_g + (n_c - n_g) * F(x)
    if n(L / 2) >= 0:
        return 0.0
    x_pn = brentq(n, 0.0, L / 2, xtol=1e-16, rtol=1e-14) if n(0.0) > 0 else 0.0
    k = lambda x: np.sqrt(np.pi * max(-n(x), 0.0))
    return 2 * quad(k, x_pn, L / 2, limit=400, epsabs=1e-12, epsrel=1e-11,
                    points=[min(x_pn + 20 * lam, L / 2 * 0.999)])[0]


def x_pn_of(kg, L, n_c, lam, tail):
    n_g = -kg ** 2 / np.pi
    f = TAILS[tail]
    n = lambda x: n_g + (n_c - n_g) * (f(x, lam) + f(L - x, lam))
    return brentq(n, 0.0, L / 2, xtol=1e-16) if n(0.0) > 0 and n(L / 2) < 0 else np.nan


def L_app(kg, L, n_c, lam, tail, h=1e-3):
    return (phase(kg * (1 + h), L, n_c, lam, tail) - phase(kg * (1 - h), L, n_c, lam, tail)) / (2 * h * kg)


def main():
    rows_v = []
    # ---- validation: n_c -> 0, uniform cavity
    for name, L, _, kg in CALADO:
        for tail in TAILS:
            ph = phase(kg, L, 0.0, 5 * NM, tail)
            la = L_app(kg, L, 0.0, 5 * NM, tail)
            rows_v.append(dict(device=name, tail=tail, phi_over_kgL=ph / (kg * L), Lapp_over_L=la / L,
                               err=max(abs(ph / (kg * L) - 1), abs(la / L - 1))))
    vmax = max(r["err"] for r in rows_v)
    print(f"VALIDATION n_c=0: max |phi/(k L)-1|, |L_app/L-1| = {vmax:.2e} -> {'PASS' if vmax < 1e-6 else 'FAIL'}")
    with open(os.path.join(HERE, "fp_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_v[0])); w.writeheader(); w.writerows(rows_v)

    ncs = [(m, W, float(cdm.contact_edge_carrier_density(W))) for m, W in WF]
    for m, W, nc in ncs:
        print(f"n_c({m}, W={W} eV) = {nc / CM2:+.3e} cm^-2")

    # ---- L_app/L and L*/L vs lambda at each Calado point
    lams = np.geomspace(0.3, 300, 61) * NM
    rows = []
    for name, L, LFP, kg in CALADO:
        for m, W, nc in ncs:
            for tail in TAILS:
                for lam in lams:
                    xp = x_pn_of(kg, L, nc, lam, tail)
                    la = L_app(kg, L, nc, lam, tail) if np.isfinite(xp) else np.nan
                    rows.append(dict(device=name, L_um=L / UM, k_um=kg * UM, metal=m, n_c_cm2=nc / CM2, tail=tail,
                                     lam_nm=lam / NM, x_pn_nm=xp / NM, Lstar_over_L=(L - 2 * xp) / L,
                                     Lapp_over_L=la / L))
    with open(os.path.join(HERE, "fp_lapp_vs_lambda.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---- per-device lambda that reproduces Calado's L_FP
    fits = []
    shared = []
    for m, W, nc in ncs:
        for tail in TAILS:
            lam_dev = {}
            for name, L, LFP, kg in CALADO:
                g = lambda lg: L_app(kg, L, nc, np.exp(lg), tail) - LFP
                grid = np.log(lams)
                vals = []
                for lg in grid:
                    try:
                        vals.append(g(lg))
                    except ValueError:
                        vals.append(np.nan)
                vals = np.array(vals)
                lam_fit = np.nan
                minr = np.nanmin(np.array([r["Lapp_over_L"] for r in rows if r["device"] == name and r["metal"] == m
                                           and r["tail"] == tail and r["Lstar_over_L"] >= 0.5]))
                # physical branch only: the cavity must exist, L* = L - 2 x_pn >= L/2.
                # Right before the two pn points meet (x_pn -> L/2) phi -> 0 and L_app
                # swings through every value; a root there (L* ~ 0.02 L) is not a cavity
                # of length ~L_FP and is rejected.
                phys = np.array([(L - 2 * x_pn_of(kg, L, nc, np.exp(lg), tail)) / L >= 0.5
                                 if np.isfinite(x_pn_of(kg, L, nc, np.exp(lg), tail)) else False for lg in grid])
                for i in range(len(grid) - 1):
                    if phys[i] and phys[i + 1] and vals[i] * vals[i + 1] < 0:
                        lam_fit = np.exp(brentq(g, grid[i], grid[i + 1], xtol=1e-10)); break
                lam_dev[name] = lam_fit
                xp = x_pn_of(kg, L, nc, lam_fit, tail) if np.isfinite(lam_fit) else np.nan
                ph = phase(kg, L, nc, lam_fit, tail) if np.isfinite(lam_fit) else np.nan
                fits.append(dict(metal=m, n_c_cm2=nc / CM2, tail=tail, device=name, L_um=L / UM, LFP_um=LFP / UM,
                                 k_um=kg * UM, n_g_cm2=-kg ** 2 / np.pi / CM2, lam_fit_nm=lam_fit / NM,
                                 x_pn_nm=xp / NM, phi_over_kLFP=ph / (kg * LFP),
                                 min_Lapp_over_L_physical_branch=minr))
            a, d = lam_dev["A"], lam_dev["D"]
            ratio = max(a, d) / min(a, d) if np.isfinite(a) and np.isfinite(d) else np.nan
            # one shared lambda for both lengths: least squares in L_app/L on the physical branch
            def cost(lg):
                c = 0.0
                for name, L, LFP, kg in CALADO:
                    xp = x_pn_of(kg, L, nc, np.exp(lg), tail)
                    if not np.isfinite(xp) or (L - 2 * xp) / L < 0.5:
                        return np.inf
                    c += (L_app(kg, L, nc, np.exp(lg), tail) / L - LFP / L) ** 2
                return c
            cs = np.array([cost(lg) for lg in np.log(lams)])
            if np.isfinite(cs).any():
                i0 = int(np.nanargmin(cs)); lam_sh = lams[i0]; rms_sh = np.sqrt(cs[i0] / 2)
            else:
                lam_sh, rms_sh = np.nan, np.nan
            shared.append(dict(metal=m, n_c_cm2=nc / CM2, tail=tail, lam_A_nm=a / NM, lam_D_nm=d / NM,
                               ratio=ratio, lam_shared_nm=lam_sh / NM, rms_Lapp_over_L_shared=rms_sh))
            print(f"   shared lambda = {lam_sh / NM:.1f} nm, RMS(L_app/L) = {rms_sh:.4f}")
            print(f"{m:15s} {tail:4s}: lambda_A = {a / NM:8.3f} nm, lambda_D = {d / NM:8.3f} nm, ratio = {ratio:.3f}")
    with open(os.path.join(HERE, "fp_calado_fit.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fits[0])); w.writeheader(); w.writerows(fits)

    # constant hard-wall shift: L_app = L - 2 delta for every n
    dA, dD = [(L - LFP) / 2 for _, L, LFP, _ in CALADO]
    shared.append(dict(metal="any", n_c_cm2=np.nan, tail="const", lam_A_nm=dA / NM, lam_D_nm=dD / NM,
                       ratio=max(dA, dD) / min(dA, dD), lam_shared_nm=(dA + dD) / 2 / NM,
                       rms_Lapp_over_L_shared=np.sqrt(np.mean([((L - 2 * (dA + dD) / 2) / L - LFP / L) ** 2
                                                               for _, L, LFP, _ in CALADO]))))
    print(f"const shift: delta_A = {dA / NM:.1f} nm, delta_D = {dD / NM:.1f} nm")
    with open(os.path.join(HERE, "fp_calado_shared.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(shared[0])); w.writeheader(); w.writerows(shared)

    # ---- figure
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for j, (name, L, LFP, kg) in enumerate(CALADO):
        for m, W, nc in ncs:
            for tail, ls in (("src", "-"), ("exp", "--")):
                sel = [r for r in rows if r["device"] == name and r["metal"] == m and r["tail"] == tail]
                ax[j].semilogx([r["lam_nm"] for r in sel], [r["Lapp_over_L"] for r in sel], ls,
                               label=f"{tail}, {m}")
        sel = [r for r in rows if r["device"] == name and r["metal"] == "Nb" and r["tail"] == "src"]
        ax[j].semilogx([r["lam_nm"] for r in sel], [r["Lstar_over_L"] for r in sel], ":", c="k",
                       label="src, Nb: L*/L (pn spacing)")
        ax[j].axhline(LFP / L, c="r", lw=2, label=f"Calado {name}: L_FP/L = {LFP / L:.2f}")
        ax[j].axhline(1, c="grey", lw=0.5)
        ax[j].axvline(5, c="grey", ls=":", lw=0.8)
        ax[j].set_ylim(0, 2.5)
        ax[j].set_xlabel("tail length λ (nm)")
        ax[j].set_ylabel("Fourier cavity length L_app / L")
        ax[j].set_title(f"Calado device {name}: L = {L / UM:.1f} µm, k_F = {kg * UM:.0f} µm⁻¹", fontsize=9)
        ax[j].legend(fontsize=6)
    fig.suptitle("I10 exp 1: WKB Fourier length of the n-p-n cavity vs contact tail (src n_c, no fit)", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fp_cavity_law.png"), dpi=150)


if __name__ == "__main__":
    main()
