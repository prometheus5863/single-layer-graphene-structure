"""I12 experiment 5 (2026-12-25): second dataset for metric (a). No-refit p/n switching-current ratio of
Amet et al. 2016 junction J3 (Science 352, 966; arXiv:1512.09083, SI Fig. S2a: MoRe edge contacts,
hBN-encapsulated graphene, L = 0.65 um, W = 4.5 um, T = 1.8 K), using the same chain as experiment 1.

Chain (nothing fitted to Amet data):
  * I11 solver geometry class (LongDevice, column-batched Schur complement; imported unchanged) at L = 0.65 um.
  * Gate: 300 nm thermal SiO2 (SI section 1) + bottom hBN of unstated thickness. Nominal C_g = 6.7e10 cm^-2/V
    (300 nm SiO2 + 20 nm hBN, eps 3.9 / 3.5); single dielectric eps_r 3.9 with d = eps/C_g, as in I11.
    Run mode 'cg50' repeats with 5.0e10 (the Calado/Ben Shalom value) as a sensitivity bound.
  * Contact levels: src W-rule Mo 4.60 eV and Re 4.96 eV bracket MoRe (as in I10/I11), computed from src unchanged.
  * Experiment-1 transfer matrix + Beenakker short-junction I_c (imported unchanged). Delta enters only the absolute
    scale (ratios are Delta-independent in the short-junction formula); L/xi ~ 1.2 for MoRe, so 'short' is marginal.
  * Null: abrupt step at the same U_c (FORGE metric c).
  * Data: amet2016_figS2a_IS_digitised.csv (upper edge of the V ~ 0 region = switching current). Data reference
    point V_NP = centre of the minimum-I_S plateau; current offset I_off = mid of the V ~ 0 band there.
    Ratios I_S(-|dV|)/I_S(+|dV|) at |dV| = 1.0, 1.5, 2.0, 2.5, 3.0, 4.0 V (0.5 V running mean, model and data alike).

ONE validation (new geometry and C_g): walls at the uniform-sheet potential phi_inf(V_g) must give a uniform sheet with
n = C_g (V_g - phi) exactly (exact solution of the Poisson-TF problem); criterion max rel err < 1e-6.

Usage: python3 amet_j3_ic_ratio.py sweep <Mo|Re> [cg50]   (one level per call; writes amet_j3_sweep_<tag>.csv)
       python3 amet_j3_ic_ratio.py analyse                (validation + comparison + figure)
"""
import csv, os, sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
I11 = os.path.join(HERE, "..", "I11-sgs-selfconsistent-contact-electrostatics")
sys.path.insert(0, I11); sys.path.insert(0, HERE)
import run_tf_poisson_sgs as e1          # noqa: E402  I11 experiment 1 (unchanged)
import run_tf_poisson_calado as e2       # noqa: E402  I11 experiment 2 (unchanged): LongDevice
import run_ic_short_junction as ic       # noqa: E402  I12 experiment 1 (unchanged): transmission, josephson

E, EPS0, KTF, UM, NM, CM2 = e1.E, e1.EPS0, e1.KTF, e1.UM, e1.NM, e1.CM2
HBV = ic.HBV
L_J3 = 0.65 * UM
EPS_R = 3.9
CG_NOM = 6.7e10 * CM2      # m^-2 / V
CG_ALT = 5.0e10 * CM2
LEVELS = {"Mo": 4.60, "Re": 4.96}
DVS = np.round(np.arange(-5.0, 4.4001, 0.04), 4)
ABS_DV = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0)


def phi_inf(Vg, cgn):
    cg = E * cgn
    f = lambda p: Vg - E * KTF * np.sign(p) * p ** 2 / cg - p
    return brentq(f, -5, 5, xtol=1e-15)


def make_dev(cgn):
    d = EPS_R * EPS0 / (E * cgn)
    return e2.LongDevice(L_J3, d), d


def level(name):
    nc = float(e1.cdm.contact_edge_carrier_density(LEVELS[name]))
    return np.sqrt(nc / KTF), nc


def sweep(name, cgtag):
    cgn = CG_ALT if cgtag == "cg50" else CG_NOM
    dev, d = make_dev(cgn)
    Uc, nc = level(name)
    widths = ic.slabs(dev)
    g = lambda Vg: dev.mid_density(dev.solve(Vg, Uc, np.full(dev.nsheet, phi_inf(Vg, cgn)))[1])
    off = brentq(g, -40.0, 0.0, xtol=1e-6)
    eps_lead = E * Uc
    ky = np.linspace(0, eps_lead / HBV, 3001)
    print(f"{name} ({cgtag}): W {LEVELS[name]} eV, n_c {nc/CM2:+.3e} cm^-2, U_c {Uc:.4f} V; C_g {cgn/CM2:.2e} cm^-2/V, d {d/NM:.1f} nm; "
          f"{dev.nsheet} sheet nodes; model device CNP {off:+.3f} V", flush=True)
    rows, phi0 = [], None
    for dv in DVS:
        Vg = dv + off
        phi, n = dev.solve(Vg, Uc, phi0 if phi0 is not None else np.full(dev.nsheet, phi_inf(Vg, cgn)))
        phi0 = phi
        T = ic.transmission(E * phi, widths, eps_lead, ky)
        SI, ST, r = ic.josephson(T, ky)
        Ts = ic.transmission([E * phi_inf(dv, cgn)], [dev.L], eps_lead, ky)
        SIs, STs, rs = ic.josephson(Ts, ky)
        nm = dev.mid_density(n)
        rows.append(dict(level=name, cg=cgtag, U_c_V=Uc, device_cnp_V=off, dVg_V=dv, n_mid_cm2=nm / CM2,
                         k_mid_per_m=np.sqrt(np.pi * abs(nm)), L_pn_um=dev.L_pn(n) / UM,
                         S_I=SI, S_T=ST, eIcRN_over_Delta=r, step_S_I=SIs, step_S_T=STs))
    fn = os.path.join(HERE, f"amet_j3_sweep_{name}_{cgtag}.csv")
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"wrote {os.path.basename(fn)} ({len(rows)} points)")


def runmean(x, y, half=0.25):
    return np.array([np.mean(y[np.abs(x - xi) <= half + 1e-9]) for xi in x])


def load_data():
    a = np.loadtxt(os.path.join(HERE, "amet2016_figS2a_IS_digitised.csv"), delimiter=",", comments="#", skiprows=13)
    V, top, bot = a[:, 1], a[:, 2], a[:, 3]
    plateau = top <= top.min() + 0.011
    vnp = float(np.mean(V[plateau]))
    ioff = float(np.mean(0.5 * (top + bot)[plateau]))
    return V - vnp, top - ioff, vnp, ioff


def analyse():
    out = []
    # ---- validation (one)
    dev, d = make_dev(CG_NOM)
    errs = []
    for Vg in (-6.0, -2.0, 3.0):
        p = phi_inf(Vg, CG_NOM)
        phi, n = dev.solve(Vg, p, np.full(dev.nsheet, p))
        nex = KTF * np.sign(p) * p ** 2
        errs.append(float(np.max(np.abs(n / nex - 1))))
    v = max(errs)
    msg = f"VALIDATION walls at phi_inf(V_g) -> uniform sheet n = C_g(V_g - phi): max rel err {v:.2e} -> {'PASS' if v < 1e-6 else 'FAIL'}"
    print(msg); out.append(dict(check="uniform sheet, L 0.65 um, C_g 6.7e10", max_rel_err=v, criterion=1e-6, result="PASS" if v < 1e-6 else "FAIL"))
    with open(os.path.join(HERE, "amet_j3_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)

    # ---- data
    dvD, isD, vnp, ioff = load_data()
    smD = runmean(dvD, isD)
    print(f"data: V_NP = {vnp:+.3f} V (I_S minimum plateau), current offset {ioff:+.3f} tick; range dV {dvD.min():+.2f} .. {dvD.max():+.2f} V")
    def ratio_at(x, y, a):
        return float(np.interp(-a, x, y) / np.interp(a, x, y))
    dataR = {a: ratio_at(dvD, smD, a) for a in ABS_DV}

    # ---- model
    rows = []
    import glob
    sweeps = {}
    for fn in sorted(glob.glob(os.path.join(HERE, "amet_j3_sweep_*.csv"))):
        r = list(csv.DictReader(open(fn)))
        sweeps[(r[0]["level"], r[0]["cg"])] = r
    for (lv, cg), R in sweeps.items():
        dv = np.array([float(r["dVg_V"]) for r in R])
        SI = np.array([float(r["S_I"]) for r in R]); SIs = np.array([float(r["step_S_I"]) for r in R])
        sm, sms = runmean(dv, SI), runmean(dv, SIs)
        for a in ABS_DV:
            m, s = ratio_at(dv, sm, a), ratio_at(dv, sms, a)
            rows.append(dict(level=lv, cg=cg, abs_dVg_V=a, data_ratio=dataR[a], model_ratio=m, model_over_data=m / dataR[a],
                             step_ratio=s, step_over_data=s / dataR[a], device_cnp_V=float(R[0]["device_cnp_V"])))
    with open(os.path.join(HERE, "amet_j3_pn_ratio.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("|dV| (V): " + "  ".join(f"{a:4.1f}" for a in ABS_DV))
    print("data   : " + "  ".join(f"{dataR[a]:.3f}" for a in ABS_DV))
    summ = []
    for (lv, cg) in sweeps:
        rr = [r for r in rows if r["level"] == lv and r["cg"] == cg]
        mr = np.array([r["model_over_data"] for r in rr]); sr = np.array([r["step_over_data"] for r in rr])
        w30 = int(np.sum(np.abs(mr - 1) <= 0.30)); off2 = int(np.sum((mr > 2) | (mr < 0.5)))
        rm, rs = float(np.sqrt(np.mean(np.log(mr) ** 2))), float(np.sqrt(np.mean(np.log(sr) ** 2)))
        print(f"{lv} {cg}: model " + "  ".join(f"{r['model_ratio']:.3f}" for r in rr) + f" | step " + "  ".join(f"{r['step_ratio']:.3f}" for r in rr))
        print(f"   model/data " + " ".join(f"{x:.2f}" for x in mr) + f"; within 30 %: {w30}/6; off > 2x: {off2}/6; RMS log: derived {rm:.3f} vs step {rs:.3f}; "
              f"model device CNP {rr[0]['device_cnp_V']:+.2f} V vs data NP {vnp:+.2f} V")
        summ.append(dict(level=lv, cg=cg, within30=w30, off2x=off2, rmslog_derived=rm, rmslog_step=rs, device_cnp_V=rr[0]["device_cnp_V"], data_vnp_V=vnp))
    with open(os.path.join(HERE, "amet_j3_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)

    # ---- hole-side FP period in k_F (SI text: dk_F ~ 6.4e6 m^-1 -> 490 nm cavity) vs model
    for (lv, cg), R in sweeps.items():
        dv = np.array([float(r["dVg_V"]) for r in R]); k = np.array([float(r["k_mid_per_m"]) for r in R])
        SI = np.array([float(r["S_I"]) for r in R]); Lpn = np.array([float(r["L_pn_um"]) for r in R])
        h = dv < -0.5
        y, kk = SI[h], k[h]
        pk = [i for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] >= y[i + 1]]
        dk = np.abs(np.diff(kk[pk]))
        print(f"{lv} {cg}: hole-side I_c maxima {len(pk)}; median dk_F {np.median(dk) if len(dk) else np.nan:.3e} m^-1 "
              f"(pi/dk -> {np.pi/np.median(dk)/UM if len(dk) else np.nan:.3f} um); L_pn {np.nanmin(Lpn[h]):.3f}-{np.nanmax(Lpn[h]):.3f} um; data 6.4e6 m^-1 (0.49 um)")

    # ---- figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(dvD, isD / np.interp(3.0, dvD, smD), "k.", ms=2, label="Amet 2016 S2a, J3 (I_S, norm. at +3 V)")
    for (lv, cg), R in sweeps.items():
        dv = np.array([float(r["dVg_V"]) for r in R]); SI = np.array([float(r["S_I"]) for r in R]); SIs = np.array([float(r["step_S_I"]) for r in R])
        ls = "-" if cg == "cgnom" else ":"
        ax[0].plot(dv, SI / np.interp(3.0, dv, runmean(dv, SI)), ls, lw=1, label=f"derived, {lv}, {cg}")
        if lv == "Mo":
            ax[0].plot(dv, SIs / np.interp(3.0, dv, runmean(dv, SIs)), "--", lw=0.8, label=f"abrupt step, Mo, {cg}")
    ax[0].set_xlabel("ΔV_G from NP (V)"); ax[0].set_ylabel("I_c / I_c(+3 V)"); ax[0].legend(fontsize=7)
    ax[0].set_title("Amet J3 (MoRe, L 0.65 µm) vs no-refit model")
    ax[1].plot(ABS_DV, [dataR[a] for a in ABS_DV], "ko-", label="data")
    for (lv, cg) in sweeps:
        rr = [r for r in rows if r["level"] == lv and r["cg"] == cg]
        ax[1].plot(ABS_DV, [r["model_ratio"] for r in rr], "o-" if cg == "cgnom" else "o:", ms=3, label=f"derived {lv} {cg}")
        ax[1].plot(ABS_DV, [r["step_ratio"] for r in rr], "s--", ms=3, mfc="none", label=f"step {lv} {cg}")
    ax[1].set_xlabel("|ΔV_G| (V)"); ax[1].set_ylabel("I_c(−|ΔV|)/I_c(+|ΔV|) (0.5 V mean)"); ax[1].set_yscale("log"); ax[1].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "amet_j3_ic_ratio.png"), dpi=150)


if __name__ == "__main__":
    if sys.argv[1] == "sweep":
        sweep(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "cgnom")
    else:
        analyse()
