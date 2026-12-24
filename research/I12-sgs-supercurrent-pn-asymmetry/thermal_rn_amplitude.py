"""I12 experiment 4 (2026-12-24): like-for-like hole-side FP amplitude ratio A(I_c)/A(R_n) with the
model R_n at the Fig. 1b temperature (20 K), nothing refitted.

Why: on 12-23 the model gave A(I_c)/A(R_n) = 1.53 vs data 3.85 / paper "roughly 3" (Ben Shalom et al.,
Nat. Phys. 12, 318 (2016), arXiv:1504.03286v2, main text p. 4), but the data R_n (Fig. 1b) is at 20 K
and the model R_n was at T = 0. k_B * 20 K = 1.72 meV vs a hole-side FP period of a few meV, so thermal
smearing should cut A(R_n).

Model (unchanged pieces imported): I11 self-consistent phi(x) on the Ben Shalom geometry, gate zero B,
leads at e U_c; run_ic_short_junction.transmission (exact Dirac transfer matrix). The normal state at
20 K is above T_C = 7.2 K, so Delta plays no role:
   G(T) = (4 e^2/h)(W/pi) int dE (-df/dE) int_0^{k_lead(E)} T(E, k_y) dk_y,
   energy E measured from E_F: every slab and the leads see eps(x) + E (rigid band; the TF
   electrostatics is kept at its T = 0 solution, see RESULT).
I_c stays the 12-21 T = 0 short-junction value (Fig. 2b T not stated; base T in a 3He/dilution fridge).
Amplitude measure: fp_amplitude_ratio.resid (12-23, unchanged): -12...-1.5 V, 0.35 V boxcar,
quadratic detrend of ln y, RMS.

ONE validation: the thermal average at T = 0.01 K must reproduce the 12-21 T = 0 R_N (ic_sweep.csv)
at 5 hole-side gate voltages, max rel err < 1e-4.

Outputs: thermal_rn_validation.csv, thermal_rn_sweep.csv, thermal_rn_amplitude.csv,
thermal_rn_amplitude.png, thermal_rn_amplitude.log (stdout)
"""
import csv, os, sys, time
import multiprocessing as mp
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "I11-sgs-selfconsistent-contact-electrostatics"))
import run_tf_poisson_sgs as tf          # noqa: E402  (I11 solver, unchanged)
import run_ic_short_junction as ij       # noqa: E402  (12-21 transmission, unchanged)
import types


def _amplitude_measure():
    """the 12-23 amplitude measure, copied verbatim from fp_amplitude_ratio.py (importing that module
    would re-run it and rewrite its outputs)."""
    src = open(os.path.join(HERE, "fp_amplitude_ratio.py")).read()
    head = src[: src.index("out = []")]          # constants, load, resid, amp only
    m = types.ModuleType("fa"); m.__file__ = os.path.join(HERE, "fp_amplitude_ratio.py")
    exec(compile(head, m.__file__, "exec"), m.__dict__)
    return m


fa = _amplitude_measure()

E, HBV, UM, CM2 = tf.E, ij.HBV, tf.UM, tf.CM2
KB = 1.380649e-23
H = ij.H
W_UM = 5.0
NKY = int(os.environ.get("I12_NKY", "3001"))   # 12-21 grid; I12_NKY=12001 for the quadrature-noise check


def g_sheet(eps, widths, eps_lead):
    """(W/pi) int T dk_y per um width, in units of (4e^2/h); same k_y grid rule as 12-21."""
    ky = np.linspace(0, eps_lead / HBV, NKY)
    T = ij.transmission(eps, widths, eps_lead, ky)
    return ij.trap(T, ky)


def G_thermal(phi, widths, Uc, TK, nE=61, span=7.5):
    """returns R_N*W (Ohm um) at temperature TK; energy grid +-span k_B T, trapezoid on -df/dE."""
    eps0, lead0 = E * phi, E * Uc
    if TK <= 0:
        ST = g_sheet(eps0, widths, lead0)
    else:
        kT = KB * TK
        Es = np.linspace(-span * kT, span * kT, nE)
        w = 1.0 / (4 * kT * np.cosh(Es / (2 * kT)) ** 2)
        w /= ij.trap(w, Es)                      # normalise the truncated kernel
        ST = ij.trap(np.array([g_sheet(eps0 + e, widths, lead0 + e) for e in Es]) * w, Es)
    G = (4 * E ** 2 / H) * ST / np.pi * UM
    return 1.0 / G


def main():
    t0 = time.time()
    dev = tf.Device(tf.L_LITH, tf.D_GATE)
    widths = ij.slabs(dev)
    n_c_nb = float(tf.cdm.contact_edge_carrier_density(tf.W_NB))
    models = (("derived_srcNb", np.sqrt(n_c_nb / tf.KTF)), ("derived_S3abest", ij.U_BEST_S3A))
    if NKY != 3001:   # quadrature-noise check: src Nb only, outputs to a separate file, no figure
        models = models[:1]
    ref = {}
    with open(os.path.join(HERE, "ic_sweep.csv")) as f:
        for r in csv.DictReader(f):
            ref[(r["model"], round(float(r["dVg_V"]), 4))] = r
    dVs = np.round(np.arange(-12.5, -0.9999, 0.1), 4)
    sweep, val = [], []
    for tag, Uc in models:
        off = brentq(lambda Vg: dev.mid_density(dev.solve(Vg, Uc)[1]), -40.0, 0.0, xtol=1e-6)
        print(f"model {tag}: U_c = {Uc:.4f} V, device CNP {off:.3f} V")
        # same continuation path as 12-21 (start at -20 V, 0.1 V steps): the solver's converged phi depends
        # on the warm start at the ~1e-4 level, so starting at -12.5 V would not reproduce ic_sweep.csv
        phi0, phis = None, []
        for dv in np.round(np.arange(-20.0, -0.9999, 0.1), 4):
            phi, n = dev.solve(dv + off, Uc, phi0)
            phi0 = phi
            if dv >= dVs[0] - 1e-9:
                phis.append(phi)
        assert len(phis) == len(dVs)
        print(f"  profiles solved at {time.time()-t0:.0f} s")
        vset = (-12.0, -9.5, -7.0, -4.5, -2.0) if tag == "derived_srcNb" else ()
        jobs = [(p, widths, Uc, 20.0) for p in phis] + [(phis[int(np.argmin(abs(dVs - v)))], widths, Uc, 0.01) for v in vset]
        with mp.Pool(4) as pool:
            out = pool.starmap(G_thermal, jobs)
        for v, r0 in zip(vset, out[len(phis):]):
            ref_rn = float(ref[(tag, v)]["RN_W_Ohm_um"])
            val.append(dict(model=tag, dVg_V=v, RN_W_T001K=r0, RN_W_1221=ref_rn, rel_err=abs(r0 / ref_rn - 1)))
        for dv, r20 in zip(dVs, out[:len(phis)]):
            r12 = ref[(tag, dv)]
            sweep.append(dict(model=tag, dVg_V=dv, RN_W_T0_1221=float(r12["RN_W_Ohm_um"]), RN_W_20K=r20,
                              Ic_uA_per_um_T0_1221=float(r12["Ic_uA_per_um"])))
        print(f"  done {tag} at {time.time()-t0:.0f} s")
    mx = max(v["rel_err"] for v in val)
    print(f"VALIDATION T = 0.01 K thermal average vs 12-21 T = 0 R_N at 5 gate voltages: max rel err {mx:.2e} -> "
          f"{'PASS' if mx < 1e-4 else 'FAIL'}")
    sfx = "" if NKY == 3001 else f"_nky{NKY}"
    for p, rows in ((f"thermal_rn_validation{sfx}.csv", val), (f"thermal_rn_sweep{sfx}.csv", sweep)):
        with open(os.path.join(HERE, p), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---- amplitudes
    _, ic = fa.load("benshalom2016_fig2b_Ic_digitised.csv"); ic = ic[ic[:, 2] == 0]
    _, rn = fa.load("benshalom2016_fig1b_Rn_digitised.csv")
    aId, aRd = fa.amp(ic[:, 0], ic[:, 1]), fa.amp(rn[:, 0], rn[:, 1])
    res = [dict(set="data (Fig. 2b I_c, Fig. 1b R_n 20 K)", A_Ic=aId, A_Rn=aRd, ratio=aId / aRd, corr=float(np.corrcoef(fa.resid(ic[:, 0], ic[:, 1]), fa.resid(rn[:, 0], rn[:, 1]))[0, 1]))]
    curves = {}
    for tag, _ in models:
        S = [s for s in sweep if s["model"] == tag]
        V = np.array([s["dVg_V"] for s in S]); Ic = np.array([s["Ic_uA_per_um_T0_1221"] for s in S])
        for lab, key in (("T=0", "RN_W_T0_1221"), ("20 K", "RN_W_20K")):
            R = np.array([s[key] for s in S])
            aI, aR = fa.amp(V, Ic), fa.amp(V, R)
            res.append(dict(set=f"{tag}, R_n {lab}", A_Ic=aI, A_Rn=aR, ratio=aI / aR, corr=float(np.corrcoef(fa.resid(V, Ic), fa.resid(V, R))[0, 1])))
            curves[(tag, lab)] = (V, R)
        # mean R_n level on the hole side vs data (absolute deficit check)
        R20 = np.array([s["RN_W_20K"] for s in S]) / W_UM
        m = (V <= -1.5) & (V >= -12)
        dm = (rn[:, 0] <= -1.5) & (rn[:, 0] >= -12)
        print(f"  {tag}: mean hole-side R_n 20 K model {R20[m].mean():.1f} Ohm vs data {rn[dm,1].mean():.1f} Ohm")
    print("\nHole-side FP amplitude, -12...-1.5 V (12-23 measure)")
    print(f"{'set':40s} {'A(Ic)':>7s} {'A(Rn)':>7s} {'ratio':>6s} {'corr':>6s}")
    for r in res:
        print(f"{r['set']:40s} {r['A_Ic']:7.4f} {r['A_Rn']:7.4f} {r['ratio']:6.2f} {r['corr']:+6.2f}")
    with open(os.path.join(HERE, f"thermal_rn_amplitude{sfx}.csv"), "w", newline="") as fh:
        fh.write("# Hole-side FP amplitude ratio, model R_n at 20 K (thermal average) vs T = 0; I_c model T = 0 (12-21).\n")
        fh.write("# Target: Ben Shalom et al., Nat. Phys. 12, 318 (2016), arXiv:1504.03286v2: ratio 'roughly 3', antiphase; digitised 3.85.\n")
        w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)

    if sfx:
        print(f"total {time.time()-t0:.0f} s"); return
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    ax[0].plot(rn[:, 0], rn[:, 1], "k.", ms=3, label="data Fig. 1b (20 K)")
    for (tag, lab), (V, R) in curves.items():
        if tag == "derived_srcNb":
            ax[0].plot(V, R / W_UM, "-" if lab == "20 K" else ":", lw=1.2, label=f"model src Nb, {lab}")
    ax[0].set_xlim(-12.5, -1); ax[0].set_xlabel("ΔV_g (V)"); ax[0].set_ylabel("R_n (Ω), W = 5 µm"); ax[0].legend(fontsize=8)
    ax[0].set_title("hole-side R_n, L = 0.25 µm (no refit)")
    ax[1].plot(fa.GRID, fa.resid(rn[:, 0], rn[:, 1]), "k-", lw=1.5, label="data R_n (20 K)")
    for (tag, lab), (V, R) in curves.items():
        if tag == "derived_srcNb":
            ax[1].plot(fa.GRID, fa.resid(V, R), "-" if lab == "20 K" else ":", lw=1.2, label=f"model R_n, {lab}")
    ax[1].set_xlabel("ΔV_g (V)"); ax[1].set_ylabel("detrended ln R_n"); ax[1].legend(fontsize=8)
    r20 = [r for r in res if r["set"] == "derived_srcNb, R_n 20 K"][0]
    ax[1].set_title(f"A(I_c)/A(R_n): data {res[0]['ratio']:.2f}, model 20 K {r20['ratio']:.2f}")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "thermal_rn_amplitude.png"), dpi=150)
    print(f"total {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
