"""I12 experiment 6 (2026-12-26): metric (a) on Amet 2016 J3 at ONE pre-declared MoRe contact level.

Pre-declared on 2026-12-25 (RESULT-2026-12-25.md section 5), before any run: the atomic-fraction-weighted work function
of 50/50 wt % MoRe from the src W-rule end members used on 12-25 (Mo 4.60 eV, Re 4.96 eV):
    x_Mo = (50/M_Mo) / (50/M_Mo + 50/M_Re),  M_Mo = 95.95, M_Re = 186.207 g/mol  ->  x_Mo = 0.660
    W_MoRe = x_Mo W_Mo + (1 - x_Mo) W_Re = 4.722 eV
Metric (a) is reported at this level and nominal C_g (6.7e10 cm^-2/V). C_g 5.0e10 is a sensitivity run only.

Everything else is the 12-25 chain, imported unchanged from amet_j3_ic_ratio.py (I11 LongDevice solver, I12 experiment-1
transfer matrix + Beenakker short-junction sum; nothing fitted to Amet data). The 12-25 output files are not touched.

ONE validation (the only new code path is the level -> sweep wiring): with x_Mo = 1 the new path must reproduce the
12-25 Mo/C_g-nominal sweep exactly -- same model device CNP and same S_I at the first sweep point (dV = -5.0 V,
initialised from phi_inf exactly as on 12-25). Criterion: rel. err < 1e-9 on both.

Usage: python3 amet_j3_more_level.py validate | sweep [cg50] | analyse
"""
import csv, os, sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import amet_j3_ic_ratio as base   # noqa: E402  (12-25, unchanged)

M_MO, M_RE = 95.95, 186.207
W_MO, W_RE = base.LEVELS["Mo"], base.LEVELS["Re"]
X_MO = (50 / M_MO) / (50 / M_MO + 50 / M_RE)
W_MORE = X_MO * W_MO + (1 - X_MO) * W_RE
TAG = "MoRe50wt"


def first_point(W, cgn):
    """Model device CNP and S_I at dV = DVS[0], exactly as base.sweep does it."""
    dev, d = base.make_dev(cgn)
    nc = float(base.e1.cdm.contact_edge_carrier_density(W)); Uc = np.sqrt(nc / base.KTF)
    widths = base.ic.slabs(dev)
    g = lambda Vg: dev.mid_density(dev.solve(Vg, Uc, np.full(dev.nsheet, base.phi_inf(Vg, cgn)))[1])
    off = brentq(g, -40.0, 0.0, xtol=1e-6)
    eps_lead = base.E * Uc
    ky = np.linspace(0, eps_lead / base.HBV, 3001)
    dv = base.DVS[0]; Vg = dv + off
    phi, n = dev.solve(Vg, Uc, np.full(dev.nsheet, base.phi_inf(Vg, cgn)))
    T = base.ic.transmission(base.E * phi, widths, eps_lead, ky)
    SI, ST, r = base.ic.josephson(T, ky)
    return off, SI


def validate():
    x = 1.0
    W = x * W_MO + (1 - x) * W_RE
    off, SI = first_point(W, base.CG_NOM)
    ref = list(csv.DictReader(open(os.path.join(HERE, "amet_j3_sweep_Mo_cgnom.csv"))))[0]
    e_off = abs(off / float(ref["device_cnp_V"]) - 1); e_si = abs(SI / float(ref["S_I"]) - 1)
    ok = max(e_off, e_si) < 1e-9
    print(f"VALIDATION x_Mo = 1 limit vs 12-25 Mo/cgnom sweep: CNP {off:+.9f} vs {float(ref['device_cnp_V']):+.9f} "
          f"(rel {e_off:.1e}); S_I(dV -5) {SI:.9e} vs {float(ref['S_I']):.9e} (rel {e_si:.1e}) -> {'PASS' if ok else 'FAIL'}")
    with open(os.path.join(HERE, "amet_j3_more_validation.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["check", "rel_err_cnp", "rel_err_SI", "criterion", "result"])
        w.writerow(["x_Mo=1 reproduces 12-25 Mo cgnom first point", e_off, e_si, 1e-9, "PASS" if ok else "FAIL"])


def sweep(cgtag):
    base.LEVELS[TAG] = W_MORE
    print(f"pre-declared level: x_Mo {X_MO:.4f}, W {W_MORE:.4f} eV")
    base.sweep(TAG, cgtag)   # writes amet_j3_sweep_MoRe50wt_<cg>.csv (new file)


def analyse():
    dvD, isD, vnp, ioff = base.load_data()
    smD = base.runmean(dvD, isD)
    rat = lambda x, y, a: float(np.interp(-a, x, y) / np.interp(a, x, y))
    dataR = {a: rat(dvD, smD, a) for a in base.ABS_DV}
    rows, summ, curves = [], [], {}
    for lv, cg in ((TAG, "cgnom"), (TAG, "cg50"), ("Mo", "cgnom"), ("Re", "cgnom")):
        fn = os.path.join(HERE, f"amet_j3_sweep_{lv}_{cg}.csv")
        if not os.path.exists(fn):
            continue
        R = list(csv.DictReader(open(fn)))
        dv = np.array([float(r["dVg_V"]) for r in R]); SI = np.array([float(r["S_I"]) for r in R])
        k = np.array([float(r["k_mid_per_m"]) for r in R]); Uc = float(R[0]["U_c_V"]); cnp = float(R[0]["device_cnp_V"])
        sm = base.runmean(dv, SI); curves[(lv, cg)] = (dv, SI, sm)
        mr = []
        for a in base.ABS_DV:
            m = rat(dv, sm, a); mr.append(m / dataR[a])
            rows.append(dict(level=lv, cg=cg, abs_dVg_V=a, data_ratio=dataR[a], model_ratio=m, model_over_data=m / dataR[a]))
        mr = np.array(mr)
        h = dv < -0.5; y, kk = SI[h], k[h]
        pk = [i for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] >= y[i + 1]]
        dk = float(np.median(np.abs(np.diff(kk[pk])))) if len(pk) > 1 else np.nan
        s = dict(level=lv, cg=cg, U_c_V=Uc, within30=int(np.sum(np.abs(mr - 1) <= 0.30)), off2x=int(np.sum((mr > 2) | (mr < 0.5))),
                 model_over_data_min=float(mr.min()), model_over_data_max=float(mr.max()),
                 rmslog=float(np.sqrt(np.mean(np.log(mr) ** 2))), device_cnp_V=cnp, data_vnp_V=vnp, hole_dkF_per_m=dk)
        summ.append(s)
        print(f"{lv:9s} {cg:5s} U_c {Uc:.4f} V: model " + " ".join(f"{r['model_ratio']:.3f}" for r in rows[-6:])
              + f" | m/d {s['model_over_data_min']:.2f}-{s['model_over_data_max']:.2f}, within 30 % {s['within30']}/6, off>2x {s['off2x']}/6,"
              f" RMS log {s['rmslog']:.3f}, CNP {cnp:+.2f} V, hole dk_F {dk:.2e} m^-1")
    print("data      : " + " ".join(f"{dataR[a]:.3f}" for a in base.ABS_DV))
    for fn, rr in (("amet_j3_more_pn_ratio.csv", rows), ("amet_j3_more_summary.csv", summ)):
        with open(os.path.join(HERE, fn), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(dvD, isD / np.interp(3.0, dvD, smD), "k.", ms=2, label="Amet 2016 SI Fig. S2a, J3 (data)")
    for (lv, cg), (dv, SI, sm) in curves.items():
        ax[0].plot(dv, SI / np.interp(3.0, dv, sm), "-" if lv == TAG and cg == "cgnom" else ":", lw=1.2 if lv == TAG else 0.8,
                   label=f"derived, {lv}, {cg}")
    ax[0].set_xlabel("ΔV_G from NP (V)"); ax[0].set_ylabel("I_c / I_c(+3 V)"); ax[0].legend(fontsize=7)
    ax[0].set_title(f"J3 at pre-declared MoRe level W = {W_MORE:.3f} eV")
    ax[1].plot(base.ABS_DV, [dataR[a] for a in base.ABS_DV], "ko-", label="data")
    for (lv, cg) in curves:
        ax[1].plot(base.ABS_DV, [r["model_ratio"] for r in rows if r["level"] == lv and r["cg"] == cg], "o-", ms=3, label=f"{lv} {cg}")
    a = np.array(base.ABS_DV); d = np.array([dataR[x] for x in a])
    ax[1].fill_between(a, d * 0.7, d * 1.3, color="0.85", label="data ±30 % (metric a)")
    ax[1].set_xlabel("|ΔV_G| (V)"); ax[1].set_ylabel("I_c(−|ΔV|)/I_c(+|ΔV|)"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "amet_j3_more_level.png"), dpi=150)


if __name__ == "__main__":
    {"validate": validate, "sweep": lambda: sweep(sys.argv[2] if len(sys.argv) > 2 else "cgnom"), "analyse": analyse}[sys.argv[1]]()
