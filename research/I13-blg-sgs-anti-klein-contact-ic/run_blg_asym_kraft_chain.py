"""I13 experiment 4 (2027-01-02): back-gate layer asymmetry u(x) added to the 01-01 no-refit BLG chain on the Kraft 2018
geometry (Kraft et al., Nat. Commun. 9, 1722 (2018), doi:10.1038/s41467-018-04153-4, Fig. 3c). Rule pre-declared and
committed before running: PREDECLARE-2027-01-02.md.

  1. Electrostatics + sheet + contact level: the 01-01 chain (run_blg_kraft_ic_chain.py, imported unchanged): BLG TF-Poisson
     on L 950 nm, C_g 4e11 cm^-2/V, d 53.9 nm, Ti wall U_c 0.3047 V (src W-rule n_c +1.535e13 cm^-2), gate zero B.
  2. u(x) = u_H(n_g(x)), n_g(x) = C_g (V_g - phi(x)) / e (local gate-induced density). u_H(n): McCann single-gate Hartree
     (E. McCann, PRB 74, 161403(R) (2006), doi:10.1103/PhysRevB.74.161403) solved in the 4-band H (v 1e6 m/s, gamma1 0.381 eV,
     no gamma3), T = 0: u = e c0 n_far / (eps0 eps_r), n_far from all occupied states (full-sea polarisation, cutoff
     hbar v k = 3 eV). c0 0.335 nm; eps_r 1 primary, 2 sensitivity. Far layer (layer 1, A1 B1) at +u/2, gate-side layer
     (A2 B2) at -u/2. Leads (BLG at e U_c) carry u(C_g (V_g - U_c)).
  3. Transport: the 01-01 4-band Redheffer S-matrix (star/interface/propagate imported unchanged from
     run_blg_pn_transmission.py); only the slab matrix M gains the layer potentials:
        a1 = (eps - u/2)/(hbar v) in the A1/B1 rows, a2 = (eps + u/2)/(hbar v) in the A2/B2 rows.
     I12 Beenakker short-junction sum, unchanged. Nulls: abrupt BLG step with the same uniform u; ML chain from 01-01.

ONE validation (the new M with u): uniform gapped BLG at k_y = 0, the lowest |E - V| with a propagating mode must equal the
exact band edge (Mexican-hat rim) u gamma1 / (2 sqrt(u^2 + gamma1^2)), i.e. gap = u gamma1 / sqrt(u^2 + gamma1^2).
Criterion: rel err < 1e-6 at u = 0.02, 0.05, 0.1, 0.2 eV.

Usage: python3 run_blg_asym_kraft_chain.py validate | utable | sweep <epsr> | analyse
"""
import csv, os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_blg_kraft_ic_chain as kc      # noqa: E402  I13 exp 3 (unchanged)
import run_blg_pn_transmission as bt     # noqa: E402  I13 exp 1 (unchanged)

E, EPS0, CM2, NM = kc.E, kc.EPS0, kc.CM2, kc.NM
HBV, G1 = bt.HBV, bt.G1                  # eV nm, eV
C0 = 0.335 * NM
TINY = bt.TINY


# ---------------------------------------------------------------- transport with layer asymmetry
def mmat_u(eps, u, ky):
    e1, e2 = eps - 0.5 * u, eps + 0.5 * u
    if abs(e1) < TINY: e1 = TINY
    if abs(e2) < TINY: e2 = -TINY
    a1, a2, g = e1 / HBV, e2 / HBV, G1 / HBV
    M = np.zeros((len(ky), 4, 4), complex)
    M[:, 0, 0] = ky; M[:, 0, 1] = 1j * a1; M[:, 0, 2] = -1j * g
    M[:, 1, 0] = 1j * a1; M[:, 1, 1] = -ky
    M[:, 2, 2] = ky; M[:, 2, 3] = 1j * a2
    M[:, 3, 1] = -1j * g; M[:, 3, 2] = 1j * a2; M[:, 3, 3] = -ky
    return M


def modes_u(eps, u, ky):
    """bt.modes with mmat_u in place of mmat (same classification and normalisation)."""
    lam, U = np.linalg.eig(mmat_u(eps, u, ky))
    flux = np.real(np.einsum("kim,ij,kjm->km", U.conj(), bt.JX, U))
    scale = np.abs(lam).max(axis=1, keepdims=True) + 1e-30
    prop = np.abs(lam.real) < 1e-7 * scale
    right = np.where(prop, flux > 0, lam.real < 0)
    if not np.all(right.sum(axis=1) == 2):
        raise RuntimeError("mode classification failed (right-going count != 2)")
    nrm = np.where(prop, np.sqrt(np.abs(flux) + 1e-300), np.linalg.norm(U, axis=1))
    U = U / nrm[:, None, :]
    order = np.argsort(~right, axis=1, kind="stable")
    take = lambda A: np.take_along_axis(A, order, axis=1)
    lam_s, prop_s = take(lam), take(prop)
    U_s = np.take_along_axis(U, order[:, None, :].repeat(4, axis=1), axis=2)
    return U_s[:, :, :2], lam_s[:, :2], U_s[:, :, 2:], lam_s[:, 2:], prop_s[:, :2], prop_s[:, 2:]


def transmission_u(eps_slabs, u_slabs, widths, eps_lead, u_lead, ky):
    ky = np.asarray(ky, float)
    mL = modes_u(eps_lead, u_lead, ky)
    mprev, S = mL, None
    for e_j, u_j, d in zip(eps_slabs, u_slabs, widths):
        m = modes_u(e_j, u_j, ky)
        step = bt.star(bt.interface(mprev, m), bt.propagate(m, d))
        S = step if S is None else bt.star(S, step)
        mprev = m
    mR = modes_u(eps_lead, u_lead, ky)
    last = bt.interface(mprev, mR)
    S = last if S is None else bt.star(S, last)
    t = S[2]
    w = (mR[4][:, :, None] & mL[4][:, None, :]).astype(float)
    return np.sum(np.abs(t) ** 2 * w, axis=(1, 2)), mL[4].sum(axis=1)


def validate():
    rows = []
    ky0 = np.array([0.0])
    nprop = lambda e, u: int(modes_u(e, u, ky0)[4].sum())
    for u in (0.02, 0.05, 0.1, 0.2):
        exact = u * G1 / (2 * np.sqrt(u ** 2 + G1 ** 2))
        lo, hi = 1e-6, 0.5 * u          # no propagating mode at lo, one at hi (band edge lies between)
        assert nprop(lo, u) == 0 and nprop(hi, u) >= 1
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if nprop(mid, u) == 0 else (lo, mid)
        th = 0.5 * (lo + hi)
        err = abs(th / exact - 1)
        rows.append(dict(u_eV=u, threshold_eV=th, exact_half_gap_eV=exact, gap_eV=2 * th, rel_err=err))
        print(f"  u {u:.2f} eV: propagation threshold {th:.9f} eV vs exact u g1/(2 sqrt(u^2+g1^2)) {exact:.9f} eV, rel err {err:.1e}")
    worst = max(r["rel_err"] for r in rows)
    print(f"VALIDATION gapped-BLG band edge: max rel err {worst:.1e} (crit 1e-6) -> {'PASS' if worst < 1e-6 else 'FAIL'}")
    # check, not validation: u = 0 reproduces the 01-01 transmission
    ky = np.linspace(0, 0.15, 50)
    es, ws = bt.linear_pn(0.05, 20)
    Ta, _ = transmission_u(es, [0.0] * len(es), ws, 0.05, 0.0, ky)
    Tb, _ = bt.transmission_blg(es, ws, 0.05, 0.05, ky)
    print(f"  check (not validation): u = 0 vs exp-1 transmission, max |dT| {np.max(np.abs(Ta - Tb)):.1e}")
    with open(os.path.join(HERE, "asym_validation.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)


# ---------------------------------------------------------------- McCann single-gate Hartree u(n)
KG = np.concatenate([np.linspace(0, 0.8, 40001)[:-1], np.linspace(0.8, 3.0 / HBV, 6001)])   # nm^-1


def bands(u):
    hk = HBV * KG
    H = np.zeros((len(KG), 4, 4))
    H[:, 0, 0] = H[:, 1, 1] = 0.5 * u; H[:, 2, 2] = H[:, 3, 3] = -0.5 * u
    H[:, 0, 1] = H[:, 1, 0] = hk; H[:, 2, 3] = H[:, 3, 2] = hk
    H[:, 1, 2] = H[:, 2, 1] = G1
    ev, V = np.linalg.eigh(H)
    w1 = np.abs(V[:, 0, :]) ** 2 + np.abs(V[:, 1, :]) ** 2   # far-layer weight per band
    return ev, w1


def dens(mu, ev, w1):
    """(n, n_far) in nm^-2 relative to neutrality (2 bands filled, 1 per layer per k at u = 0); g_s g_v = 4."""
    occ = (ev < mu).astype(float)
    f_n = occ.sum(axis=1) - 2.0
    f_far = (occ * w1).sum(axis=1) - 1.0
    c = 4 / (2 * np.pi)
    return c * np.trapz(f_n * KG, KG), c * np.trapz(f_far * KG, KG)


def u_hartree(n_m2, epsr):
    if n_m2 == 0:
        return 0.0
    if n_m2 < 0:
        return -u_hartree(-n_m2, epsr)       # electron-hole symmetric model: u(-n) = -u(n)
    K = E * C0 / (EPS0 * epsr)          # V per m^-2
    n_nm = n_m2 * 1e-18

    def f(u):
        ev, w1 = bands(u)
        mu = brentq(lambda m: dens(m, ev, w1)[0] - n_nm, -1.0, 1.0, xtol=1e-9)
        return u - K * dens(mu, ev, w1)[1] * 1e18
    umax = K * abs(n_m2) * 1.0 + 1e-6
    return brentq(f, 0.0, umax, xtol=1e-7)


NTAB = np.linspace(0, 8e12, 41) * CM2     # m^-2


def utable():
    out = []
    for epsr in (1.0, 2.0):
        for n in NTAB:
            u = u_hartree(n, epsr)
            K = E * C0 / (EPS0 * epsr)
            out.append(dict(eps_r=epsr, n_cm2=n / CM2, u_eV=u, gap_eV=abs(u) * G1 / np.sqrt(u ** 2 + G1 ** 2),
                            screening_u_over_unscreened=(u / (K * n / 2)) if n > 0 else np.nan))
        r = [x for x in out if x["eps_r"] == epsr]
        print(f"eps_r {epsr:g}: u(1e12) {r[5]['u_eV']:.4f} eV, u(2e12) {r[10]['u_eV']:.4f}, u(4e12) {r[20]['u_eV']:.4f}; "
              f"gap(4e12) {r[20]['gap_eV']*1e3:.1f} meV; u/(K n/2) at 1e12 {r[5]['screening_u_over_unscreened']:.3f}")
    # cutoff convergence check (not validation): 3 eV -> 2 eV cutoff
    global KG
    keep = KG
    KG = KG[KG <= 2.0 / HBV]
    u2 = u_hartree(2e12 * CM2, 1.0)
    KG = keep
    u3 = [x["u_eV"] for x in out if x["eps_r"] == 1.0][10]
    print(f"  cutoff check (not validation): u(2e12, eps_r 1) at 2 eV cutoff {u2:.5f} vs 3 eV {u3:.5f} (rel {abs(u2/u3-1):.1e})")
    with open(os.path.join(HERE, "asym_u_table.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)


def load_u(epsr):
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "asym_u_table.csv"))) if float(r["eps_r"]) == epsr]
    nn = np.array([float(r["n_cm2"]) for r in rows]) * CM2
    uu = np.array([float(r["u_eV"]) for r in rows])
    return lambda n: np.sign(n) * np.interp(np.abs(n), nn, uu)


# ---------------------------------------------------------------- chain
def ic_point(args):
    phi, u, wnm, Uc, u_lead, kmax = args
    ky = np.linspace(0.0, kmax, kc.NKY)
    T, npin = transmission_u(phi, u, wnm, Uc, u_lead, ky)
    assert np.all(npin == 1), "more than one propagating lead channel"
    T = np.clip(T, 0.0, 1.0 - 1e-14)
    SI, ST, _ = kc.ic.josephson(T, ky)
    return SI, ST


def sweep(epsr):
    t0 = time.time()
    uf = load_u(epsr)
    dev = kc.get_dev()
    wnm = kc.ic.slabs(dev) / NM
    Uc, nc = kc.wall_level("Ti", True)
    g = lambda Vg: dev.mid_density(kc.solve(dev, Vg, Uc, True)[1])
    off = brentq(g, -40.0, 0.0, xtol=1e-6)
    print(f"Ti BLG eps_r {epsr:g}: U_c {Uc:.4f} V, model device CNP {off:+.3f} V", flush=True)
    jobs, meta = [], []
    for adv in kc.ABS_DV:
        for sgn in (-1, +1):
            for w in kc.WIN:
                dv = sgn * adv + w
                Vg = dv + off
                phi, n = kc.solve(dev, Vg, Uc, True)
                u = uf(kc.CGN * (Vg - phi))
                km = kc.kch(adv + 0.5, True) * 1.3 + 0.005
                jobs.append((list(phi), list(u), list(wnm), Uc, float(uf(kc.CGN * (Vg - Uc))), km))
                meta.append(("BLG", adv, sgn, w, u[len(u) // 2]))
                p0 = kc.phi_inf(dv, True); us = float(uf(kc.CGN * (dv - p0)))
                jobs.append(([p0], [us], [kc.L_K / NM], Uc, float(uf(kc.CGN * (dv - Uc))), km))
                meta.append(("step", adv, sgn, w, us))
    with Pool(4) as pool:
        res = pool.map(ic_point, jobs, chunksize=1)
    out = [dict(eps_r=epsr, model=m, abs_dV=a, sign=s, win=w, u_mid_eV=um, S_I=SI, S_T=ST)
           for (m, a, s, w, um), (SI, ST) in zip(meta, res)]
    fn = os.path.join(HERE, f"asym_sweep_epsr{epsr:g}.csv")
    with open(fn, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)
    print(f"  {len(jobs)} points, {time.time()-t0:.0f} s; wrote {os.path.basename(fn)}")


def analyse():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    data = {}
    for r in csv.DictReader(open(os.path.join(HERE, "kraft_ic_pn_ratio.csv"))):
        data.setdefault(float(r["V_cnp"]), {})[float(r["dV"])] = float(r["ratio"])
    d0 = np.array([data[-0.37][a] for a in kc.ABS_DV])
    prev = {(r["model"], float(r["abs_dV"])): float(r["model_ratio"])
            for r in csv.DictReader(open(os.path.join(HERE, "kraft_chain_comparison.csv"))) if r["level"] == "Ti"}
    out, summ = [], []
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    x = 0.4 * np.array(kc.ABS_DV)
    for epsr in (1.0, 2.0):
        rows = list(csv.DictReader(open(os.path.join(HERE, f"asym_sweep_epsr{epsr:g}.csv"))))
        for m in ("BLG", "step"):
            rat, umid = [], []
            for a in kc.ABS_DV:
                sel = lambda s, k="S_I": np.mean([float(r[k]) for r in rows if r["model"] == m and float(r["abs_dV"]) == a and int(r["sign"]) == s])
                rat.append(sel(-1) / sel(+1)); umid.append((sel(-1, "u_mid_eV"), sel(+1, "u_mid_eV")))
            rat = np.array(rat); q = rat / d0
            for a, rr, qq, dd, (uh, ue) in zip(kc.ABS_DV, rat, q, d0, umid):
                out.append(dict(eps_r=epsr, model=m, abs_dV=a, n_1e12=0.4 * a, u_mid_hole_eV=uh, u_mid_elec_eV=ue,
                                model_ratio=rr, ratio_u0_0101=prev[(m, a)], data_ratio=dd, model_over_data=qq))
            s = dict(eps_r=epsr, model=m, within30=int(np.sum(np.abs(q - 1) <= 0.3)), ge_1p3=int(np.sum(q >= 1.3)),
                     off_gt2x=int(np.sum((q > 2) | (q < 0.5))), rms_log10=float(np.sqrt(np.mean(np.log10(q) ** 2))),
                     min_q=float(q.min()), max_q=float(q.max()))
            summ.append(s)
            print(f"eps_r {epsr:g} {m:4s}: ratio {np.round(rat,3)} (u=0: {np.round([prev[(m,a)] for a in kc.ABS_DV],3)})  "
                  f"model/data {q.min():.2f}-{q.max():.2f}  within 30 %: {s['within30']}/6  >=1.3x: {s['ge_1p3']}/6  "
                  f"off > 2x: {s['off_gt2x']}/6  RMS log10 {s['rms_log10']:.3f}")
            sty = {(1.0, "BLG"): "bo-", (2.0, "BLG"): "c^-", (1.0, "step"): "m^--", (2.0, "step"): "mv:"}[(epsr, m)]
            lab = {"BLG": "BLG derived + u(x)", "step": "null: abrupt BLG step + u"}[m] + f", eps_r {epsr:g}" + (" (primary)" if epsr == 1 else " (sensitivity)")
            ax[0].plot(x, rat, sty, label=lab); ax[1].plot(x, q, sty, label=lab)
    ml = np.array([prev[("ML", a)] for a in kc.ABS_DV]); b0 = np.array([prev[("BLG", a)] for a in kc.ABS_DV])
    ax[0].plot(x, b0, "k.--", label="BLG derived, u = 0 (01-01)"); ax[0].plot(x, ml, "gs--", label="null: ML chain (01-01)")
    ax[1].plot(x, b0 / d0, "k.--", label="u = 0 (01-01)")
    ax[0].plot(x, d0, "rs-", lw=2, label="Kraft 2018 Fig. 3c (V_CNP -0.37 V)")
    ax[0].set_xlabel("|n| (1e12 cm^-2)"); ax[0].set_ylabel("I_c(hole) / I_c(electron)"); ax[0].set_ylim(0, 0.35); ax[0].legend(fontsize=6.5)
    ax[0].set_title("BLG JJ (Ti/Al, L 950 nm): + back-gate layer asymmetry, no refit")
    ax[1].axhspan(0.7, 1.3, color="0.88"); ax[1].axhline(2, color="k", ls=":")
    ax[1].set_xlabel("|n| (1e12 cm^-2)"); ax[1].set_ylabel("model / data"); ax[1].set_ylim(0, 3); ax[1].legend(fontsize=6.5)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "asym_chain_ic_ratio.png"), dpi=150)
    for fn, rr in (("asym_chain_comparison.csv", out), ("asym_chain_summary.csv", summ)):
        with open(os.path.join(HERE, fn), "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rr[0])); wr.writeheader(); wr.writerows(rr)


if __name__ == "__main__":
    {"validate": validate, "utable": utable, "sweep": lambda: sweep(float(sys.argv[2])), "analyse": analyse}[sys.argv[1]]()
