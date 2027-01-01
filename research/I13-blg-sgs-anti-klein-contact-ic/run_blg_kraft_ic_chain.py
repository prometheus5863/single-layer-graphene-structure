"""I13 experiment 3 (2027-01-01): no-refit BLG chain on the Kraft 2018 geometry -> hole/electron I_c ratio vs
kraft_ic_pn_ratio.csv (Kraft et al., Nat. Commun. 9, 1722 (2018), doi:10.1038/s41467-018-04153-4, Fig. 3c).

Chain (nothing fitted to Kraft data; levels pre-declared in PREDECLARE-2026-12-30.md):
  1. Electrostatics: I11 LongDevice geometry class (imported unchanged; edge contacts = Dirichlet walls at U_c, back gate
     at z = -d, one dielectric eps_r 3.9) at L = 950 nm. Gate: Kraft's own conversion n ~ 4e12 cm^-2 at 10 V ->
     C_g = 4e11 cm^-2/V, d = eps_r eps0 / (e C_g) = 53.9 nm (real stack: 35 nm hBN + 20 nm Al2O3; single-eps approximation).
  2. Sheet: BLG Thomas-Fermi with the low-energy 4-band density n = sgn(phi) (e phi)(e phi + gamma1) / (pi hbar^2 v^2)
     (exact for |e phi| < gamma1 = 0.381 eV; no gap, no gamma3). Newton on the sheet as in I11, new n(phi) only.
  3. Contact level: n_c = src contact_edge_carrier_density(W) (src unchanged): Ti 4.33 eV primary (+1.535e13 cm^-2),
     Al 4.28 eV sensitivity only. Pre-declared on 12-30 as 'n_c from the src W-rule'; here the wall potential U_c is the
     BLG potential carrying that n_c (Ti: 0.3047 V). Decided before any model output was seen.
  4. Transport: I13 experiment-1 4-band S-matrix transmission (imported unchanged) through the solved eps(x) = e phi(x),
     leads = BLG at e U_c (one propagating channel per k_y since U_c < gamma1, asserted), I12 Beenakker short-junction sum
     (imported unchanged; ratios are Delta-independent). Model gate zero B (dV from the model device CNP), as in I11/I12.
     Each ratio point is the mean I_c over dV +- 0.5 V (5 points), for both model and nulls.
  5. Nulls (FORGE metric c): (i) the I12 monolayer chain on the same geometry (ML TF, ML wall at the same n_c, ML
     transmission); (ii) abrupt BLG step: leads at BLG U_c, channel uniform at the uniform-sheet level for the same dV.

ONE validation (new BLG sheet + new geometry): walls at the uniform-sheet potential phi_inf(V_g) must give a uniform sheet
with n = C_g (V_g - phi) exactly; criterion max rel err < 1e-6 at V_g = -6, -1, +4 V.

Usage: python3 run_blg_kraft_ic_chain.py validate | sweep <Ti|Al> | analyse
"""
import csv, os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(R, "I11-sgs-selfconsistent-contact-electrostatics"))
sys.path.insert(0, os.path.join(R, "I12-sgs-supercurrent-pn-asymmetry"))
sys.path.insert(0, HERE)
import run_tf_poisson_sgs as e1          # noqa: E402  I11 exp 1 (unchanged): constants, src import
import run_tf_poisson_calado as e2       # noqa: E402  I11 exp 2 (unchanged): LongDevice
import run_ic_short_junction as ic       # noqa: E402  I12 exp 1 (unchanged): josephson, slabs
import run_blg_pn_transmission as bt     # noqa: E402  I13 exp 1 (unchanged): transmission_blg

E, EPS0, KTF, UM, NM, CM2 = e1.E, e1.EPS0, e1.KTF, e1.UM, e1.NM, e1.CM2
G1V = bt.G1                              # gamma1 in V (eV/e)
L_K = 0.95 * UM
EPS_R = 3.9
CGN = 4e11 * CM2                         # m^-2 / V
CG = E * CGN
D_K = EPS_R * EPS0 / CG
LEVELS = {"Ti": 4.33, "Al": 4.28}
ABS_DV = (1.0, 2.0, 4.0, 6.0, 8.0, 9.5)
WIN = (-0.5, -0.25, 0.0, 0.25, 0.5)
NKY = 1200


def n_blg(phi):
    return KTF * (phi * np.abs(phi) + G1V * phi)


def n_ml(phi):
    return KTF * phi * np.abs(phi)


def phi_inf(Vg, blg=True):
    f = lambda p: Vg - E * (n_blg(p) if blg else n_ml(p)) / CG - p
    return brentq(f, -5, 5, xtol=1e-15)


def solve(dev, Vg, Uc, blg=True, phi0=None):
    """I11 Newton (same reduction phi = a Vg + b Uc - G e n dx) with the BLG or ML n(phi)."""
    base = dev.a * Vg + dev.b * Uc
    W = dev.G * (E * dev.dxs)[None, :]
    phi = np.full(dev.nsheet, phi_inf(Vg, blg)) if phi0 is None else phi0.copy()
    for it in range(300):
        nn = n_blg(phi) if blg else n_ml(phi)
        dn = KTF * (2 * np.abs(phi) + (G1V if blg else 0.0))
        F = phi - base + W @ nn
        J = np.eye(dev.nsheet) + W * dn[None, :]
        step = np.linalg.solve(J, -F)
        s = min(1.0, 0.2 / max(np.max(np.abs(step)), 1e-30))
        phi = phi + s * step
        if np.max(np.abs(step)) < 1e-12:
            break
    else:
        raise RuntimeError("Newton did not converge")
    return phi, (n_blg(phi) if blg else n_ml(phi))


def wall_level(name, blg=True):
    nc = float(e1.cdm.contact_edge_carrier_density(LEVELS[name]))
    U = brentq(lambda u: (n_blg(u) if blg else n_ml(u)) - nc, 0.0, 2.0, xtol=1e-14)
    return U, nc


DEV = None


def get_dev():
    global DEV
    if DEV is None:
        DEV = e2.LongDevice(L_K, D_K)
    return DEV


def ic_point(args):
    eps_slabs, widths_nm, eps_lead, kmax, mono = args
    ky = np.linspace(0.0, kmax, NKY)
    T, npin = bt.transmission_blg(eps_slabs, widths_nm, eps_lead, eps_lead, ky, mono=mono)
    assert np.all(npin == 1), "more than one propagating lead channel"
    T = np.clip(T, 0.0, 1.0 - 1e-14)
    SI, ST, r = ic.josephson(T, ky)
    return SI, ST


def kch(dv, blg):
    n = abs(CGN * dv) * 1e-18            # nm^-2 (parallel plate; only sets the k_y window)
    return np.sqrt(np.pi * n)


def validate():
    dev = get_dev()
    rows = []
    for Vg in (-6.0, -1.0, 4.0):
        p = phi_inf(Vg)
        phi, n = solve(dev, Vg, p)
        ref = CGN * (Vg - phi)
        err = float(np.max(np.abs(n / ref - 1)))
        rows.append(dict(Vg=Vg, phi_inf=p, n_ref_cm2=CGN * (Vg - p) / CM2, max_rel_err=err))
        print(f"  V_g {Vg:+.1f}: uniform BLG sheet n {CGN*(Vg-p)/CM2:+.4e} cm^-2, max rel err {err:.2e}")
    worst = max(r["max_rel_err"] for r in rows)
    print(f"VALIDATION BLG uniform sheet (walls at phi_inf), L 950 nm, d {D_K/NM:.1f} nm, {dev.nsheet} sheet nodes: "
          f"max rel err {worst:.2e} (crit 1e-6) -> {'PASS' if worst < 1e-6 else 'FAIL'}")
    with open(os.path.join(HERE, "kraft_chain_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def sweep(name):
    t0 = time.time()
    dev = get_dev()
    wnm = ic.slabs(dev) / NM
    out = []
    for model, blg in (("BLG", True), ("ML", False)):
        Uc, nc = wall_level(name, blg)
        g = lambda Vg: dev.mid_density(solve(dev, Vg, Uc, blg)[1])
        off = brentq(g, -40.0, 0.0, xtol=1e-6)
        print(f"{name} {model}: n_c {nc/CM2:+.4e} cm^-2, U_c {Uc:.4f} V, model device CNP {off:+.3f} V", flush=True)
        jobs, meta = [], []
        for adv in ABS_DV:
            for sgn in (-1, +1):
                for w in WIN:
                    dv = sgn * adv + w
                    phi, n = solve(dev, dv + off, Uc, blg)
                    km = kch(adv + 0.5, blg) * 1.3 + 0.005
                    jobs.append((list(phi), list(wnm), Uc, km, not blg)); meta.append((model, adv, sgn, w, dev.mid_density(n), dev.L_pn(n)))
                    if blg:   # abrupt BLG step null, same leads, uniform channel at the same dV
                        jobs.append(([phi_inf(dv, True)], [L_K / NM], Uc, km, False)); meta.append(("step", adv, sgn, w, CGN * (dv - phi_inf(dv)), np.nan))
        with Pool(4) as pool:
            res = pool.map(ic_point, jobs, chunksize=1)
        for (m, adv, sgn, w, nmid, lpn), (SI, ST) in zip(meta, res):
            out.append(dict(level=name, model=m, U_c_V=Uc, device_cnp_V=off if m != "step" else 0.0, abs_dV=adv, sign=sgn,
                            win=w, n_mid_cm2=nmid / CM2, L_pn_um=lpn / UM if np.isfinite(lpn) else np.nan, S_I=SI, S_T=ST))
        print(f"  {len(jobs)} transmission points done, {time.time()-t0:.0f} s", flush=True)
    fn = os.path.join(HERE, f"kraft_chain_sweep_{name}.csv")
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(f"wrote {os.path.basename(fn)}")


def analyse():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    data = {}
    for r in csv.DictReader(open(os.path.join(HERE, "kraft_ic_pn_ratio.csv"))):
        data.setdefault(float(r["V_cnp"]), {})[float(r["dV"])] = float(r["ratio"])
    d0 = np.array([data[-0.37][a] for a in ABS_DV])
    out, summ = [], []
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for lev in ("Ti", "Al"):
        rows = list(csv.DictReader(open(os.path.join(HERE, f"kraft_chain_sweep_{lev}.csv"))))
        for m in ("BLG", "ML", "step"):
            rat = []
            for a in ABS_DV:
                sel = lambda s: np.mean([float(x["S_I"]) for x in rows if x["model"] == m and float(x["abs_dV"]) == a and int(x["sign"]) == s])
                rat.append(sel(-1) / sel(+1))
            rat = np.array(rat); q = rat / d0
            for a, rr, qq, dd in zip(ABS_DV, rat, q, d0):
                out.append(dict(level=lev, model=m, abs_dV=a, n_1e12=0.4 * a, model_ratio=rr, data_ratio=dd, model_over_data=qq))
            s = dict(level=lev, model=m, within30=int(np.sum(np.abs(q - 1) <= 0.3)), off_gt2x=int(np.sum((q > 2) | (q < 0.5))),
                     rms_log10=float(np.sqrt(np.mean(np.log10(q) ** 2))), min_q=float(q.min()), max_q=float(q.max()))
            summ.append(s)
            print(f"{lev:2s} {m:4s}: ratio {np.round(rat,3)}  model/data {q.min():.2f}-{q.max():.2f}  within 30 %: {s['within30']}/6  "
                  f"off > 2x: {s['off_gt2x']}/6  RMS log10 {s['rms_log10']:.3f}")
            if lev == "Ti":
                ax[0].plot(0.4 * np.array(ABS_DV), rat, {"BLG": "bo-", "ML": "gs--", "step": "m^--"}[m],
                           label={"BLG": "BLG derived profile (Ti, no refit)", "ML": "null: ML chain", "step": "null: abrupt BLG step"}[m])
                ax[1].plot(0.4 * np.array(ABS_DV), q, {"BLG": "bo-", "ML": "gs--", "step": "m^--"}[m], label=m)
    for cnp, st in ((-0.37, "rs-"), (-0.9, "rv:"), (0.16, "r^:")):
        ax[0].plot([0.4 * a for a in ABS_DV], [data[cnp][a] for a in ABS_DV], st, label=f"Kraft 2018 Fig. 3c, V_CNP {cnp:+.2f} V")
    ax[0].set_xlabel("|n| (1e12 cm^-2)"); ax[0].set_ylabel("I_c(hole) / I_c(electron)"); ax[0].set_ylim(0, 0.35); ax[0].legend(fontsize=7)
    ax[0].set_title("BLG JJ (Ti/Al, L 950 nm): no-refit chain vs data")
    ax[1].axhspan(0.7, 1.3, color="0.88", label="metric (a) band"); ax[1].axhline(2, color="k", ls=":", label="kill (2) line")
    ax[1].set_xlabel("|n| (1e12 cm^-2)"); ax[1].set_ylabel("model / data (V_CNP -0.37 V)"); ax[1].set_ylim(0, 4.2); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "kraft_chain_ic_ratio.png"), dpi=150)
    for fn, rr in (("kraft_chain_comparison.csv", out), ("kraft_chain_summary.csv", summ)):
        with open(os.path.join(HERE, fn), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
    # data V_CNP bracket, Ti BLG only (soft points at |dV| <= 2 V)
    rows = list(csv.DictReader(open(os.path.join(HERE, "kraft_chain_sweep_Ti.csv"))))
    for cnp in (-0.9, 0.16):
        qs = []
        for a in ABS_DV:
            if np.isnan(data[cnp][a]):
                continue
            sel = lambda s: np.mean([float(x["S_I"]) for x in rows if x["model"] == "BLG" and float(x["abs_dV"]) == a and int(x["sign"]) == s])
            qs.append((a, sel(-1) / sel(+1) / data[cnp][a]))
        print(f"Ti BLG vs data at V_CNP {cnp:+.2f}: " + ", ".join(f"|dV| {a:g}: {q:.2f}" for a, q in qs))


if __name__ == "__main__":
    {"validate": lambda: validate(), "sweep": lambda: sweep(sys.argv[2]), "analyse": lambda: analyse()}[sys.argv[1]]()
