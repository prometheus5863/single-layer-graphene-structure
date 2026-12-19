"""I11 experiment 2 (2026-12-19): the same self-consistent gate-screened Poisson + nonlinear
Thomas-Fermi S-graphene-S solver as experiment 1 (run_tf_poisson_sgs.py, imported unchanged
for its constants and grid helper), now in the Calado 2015 geometry (MoRe edge contacts,
L = 1.0 and 1.5 um), compared with Calado's Fourier cavity lengths L_FP (A: L 1.5 -> 1.3 um,
D: L 1.0 -> 0.8 um; arXiv:1501.06817, SI Fig. S3).

Geometry fixed from the paper (read 2026-12-19, ar5iv stored copy + arXiv PDF snippet):
  * hBN/graphene/hBN on 285 nm thermal SiO2/Si (back gate), MoRe 1D edge contacts.
  * no capacitance printed; Fig. 1 carries a twin axis V_gate = -20..20 V <-> n = -10..10
    x10^11 cm^-2, i.e. C_g = 5e10 cm^-2/V (the only value consistent with 285 nm SiO2 +
    bottom hBN, whose parallel-plate bound is 7.6e10).  This is the same C_g as Ben Shalom,
    so d = 431 nm at the uniform eps_r = 3.9 of experiment 1: the two geometries differ
    only in L (and in the SC).
Observable: WKB hole-cavity phase phi = int_{x_pn}^{L-x_pn} k(x) dx, k = sqrt(pi |n(x)|), on the
solved n(x); Fourier length L_app = d phi / d k_mid, with k_mid = sqrt(pi |n_mid|) the
mid-channel wavevector (Calado's n is from Shubnikov-de Haas, i.e. the bulk of the channel, so
no gate-zero convention enters).  Two readings:
  (P) point slope at I10's k_g (A 292, D 220 um^-1, from Calado's mode indices);
  (W) window slope (phi(k2) - phi(k1)) / (k2 - k1) over k_mid = 100..217 um^-1
      (|n| 0.32..1.5e12 cm^-2, the p-branch reach of +-30 V at 5e10 cm^-2/V).
Contact levels U_c (V): src W-rule Mo 4.60 eV and Re 4.96 eV bracket MoRe (as I10), Nb 4.30 eV,
the experiment-1 S3a chi2-best 0.286 V, and a scan for the one U_c that best fits A and D.

ONE validation: no contact step (U_c = phi_inf(V_g)) -> uniform sheet -> L_app = L exactly.
Outputs: calado_validation.csv, calado_lapp.csv, calado_uc_scan.csv, calado_profiles.csv,
tf_poisson_calado.png; stdout -> run_tf_poisson_calado.log
"""
import csv, os, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_tf_poisson_sgs as e1  # noqa: E402  (experiment 1, unchanged)
from run_tf_poisson_sgs import E, EPS0, KTF, UM, NM, CM2, CG_N, EPS_R, D_GATE, graded, phi_inf  # noqa: E402
cdm = e1.cdm  # src graphene_contact_doping_model, unchanged

CALADO = [("A", 1.5 * UM, 1.3 * UM, 121 * np.pi / (1.3 * UM)),
          ("D", 1.0 * UM, 0.8 * UM, 56 * np.pi / (0.8 * UM))]
KWIN = (100.0 / UM, 217.0 / UM)


class LongDevice(e1.Device):
    """experiment-1 Device with the Schur complement built in column batches (memory)."""
    def __init__(self, L, d, eps_r=EPS_R, Xe=0.4 * UM, H=0.6 * UM, hmin=0.25 * NM, hx_max=4 * NM):
        self.L, self.d = L, d
        hz_max = 8 * NM
        xl = graded(-Xe, 0.0, hmin, 20 * NM, 1.10, refine_a=False, refine_b=True)
        xc = graded(0.0, L, hmin, hx_max, 1.08)
        xr = graded(L, L + Xe, hmin, 20 * NM, 1.10, refine_a=True, refine_b=False)
        x = np.unique(np.concatenate([xl, xc, xr]))
        zb = graded(-d, 0.0, hmin, hz_max, 1.08, refine_a=False, refine_b=True)
        zt = graded(0.0, H, hmin, hz_max, 1.08, refine_a=True, refine_b=False)
        z = np.unique(np.concatenate([zb, zt]))
        self.x, self.z = x, z
        nx, nz = len(x), len(z)
        eps = eps_r * EPS0
        tol = 1e-15
        jz0 = int(np.argmin(abs(z)))
        X, Z = np.meshgrid(x, z, indexing="ij")
        metal = ((X <= tol) | (X >= L - tol)) & (Z >= -tol)
        gate = np.zeros_like(metal); gate[:, 0] = True
        unknown = ~(metal | gate)
        idx = -np.ones((nx, nz), int); idx[unknown] = np.arange(unknown.sum())
        N = int(unknown.sum())
        def widths(g):
            w = np.zeros(len(g)); w[1:] += 0.5 * np.diff(g); w[:-1] += 0.5 * np.diff(g); return w
        wx, wz = widths(x), widths(z)
        # vectorised 5-point assembly (same stencil as experiment 1)
        rows, cols, vals = [], [], []
        bU = np.zeros(N); bV = np.zeros(N); diag = np.zeros(N)
        I, J = np.nonzero(unknown); K0 = idx[I, J]
        for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            ii, jj = I + di, J + dj
            ok = (ii >= 0) & (ii < nx) & (jj >= 0) & (jj < nz)
            i0, j0, i1, j1, k = I[ok], J[ok], ii[ok], jj[ok], K0[ok]
            if di:
                h = np.abs(x[i1] - x[i0]); w = wz[j0]
            else:
                h = np.abs(z[j1] - z[j0]); w = wx[i0]
            c = eps * w / h
            np.add.at(diag, k, c)
            kk = idx[i1, j1]
            m_unk = kk >= 0
            rows.append(k[m_unk]); cols.append(kk[m_unk]); vals.append(-c[m_unk])
            m_met = (~m_unk) & metal[i1, j1]
            np.add.at(bU, k[m_met], c[m_met])
            m_gat = (~m_unk) & (~metal[i1, j1])
            np.add.at(bV, k[m_gat], c[m_gat])
        rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag)
        Kmat = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
        lu = spla.splu(Kmat)
        sheet_i = np.array([i for i in range(nx) if idx[i, jz0] >= 0])
        self.xs = x[sheet_i]; self.dxs = wx[sheet_i]
        ks = idx[sheet_i, jz0]
        self.a = lu.solve(bV)[ks]; self.b = lu.solve(bU)[ks]
        ns = len(ks); G = np.zeros((ns, ns))
        for s0 in range(0, ns, 40):
            cols_ = np.arange(s0, min(ns, s0 + 40))
            R = np.zeros((N, len(cols_))); R[ks[cols_], np.arange(len(cols_))] = 1.0
            G[:, cols_] = lu.solve(R)[ks, :]
        self.G = G; self.N, self.nsheet = N, ns


def phase(dev, n):
    """WKB hole phase between the two pn points (whole channel if none)."""
    xs, L = dev.xs, dev.L
    k = np.sqrt(np.pi * np.clip(-n, 0, None))
    if dev.mid_density(n) >= 0:
        return 0.0
    xl = dev.x_pn(n); xr = L - xl          # symmetric device
    xg = np.concatenate([[xl], xs[(xs > xl) & (xs < xr)], [xr]])
    kg = np.interp(xg, xs, k)
    return float(np.trapz(kg, xg))


def kmid(dev, n):
    return np.sqrt(np.pi * abs(dev.mid_density(n)))


def ssolve(dev, Vg, Uc):
    """experiment-1 Newton, started from the uniform-sheet potential (not the unscreened one)."""
    return dev.solve(Vg, Uc, phi0=np.full(dev.nsheet, phi_inf(Vg)))


def solve_at_k(dev, Uc, ktarget, cache):
    """gate voltage giving mid-channel k = ktarget on the p branch (n_mid < 0)."""
    g = lambda Vg: -dev.mid_density(ssolve(dev, Vg, Uc)[1]) - ktarget ** 2 / np.pi
    Vg = brentq(g, -90.0, 5.0, xtol=1e-9)
    phi, n = ssolve(dev, Vg, Uc)
    return Vg, n


def lapp_point(dev, Uc, k0, h=0.01):
    out = []
    for kk in (k0 * (1 - h), k0 * (1 + h)):
        Vg, n = solve_at_k(dev, Uc, kk, None)
        out.append((kmid(dev, n), phase(dev, n), dev.x_pn(n), Vg))
    (k1, p1, x1, _), (k2, p2, x2, _) = out
    return (p2 - p1) / (k2 - k1), 0.5 * (x1 + x2)


def lapp_window(dev, Uc):
    (Va, na), (Vb, nb) = solve_at_k(dev, Uc, KWIN[0], None), solve_at_k(dev, Uc, KWIN[1], None)
    return (phase(dev, nb) - phase(dev, na)) / (kmid(dev, nb) - kmid(dev, na)), dev.x_pn(na), dev.x_pn(nb)


def main():
    lev = {}
    for name, W in (("Nb 4.30", 4.30), ("Mo 4.60 (MoRe low)", 4.60), ("Re 4.96 (MoRe high)", 4.96)):
        nc = float(cdm.contact_edge_carrier_density(W)); lev[name] = np.sqrt(nc / KTF)
        print(f"src W-rule {name}: n_c = {nc/CM2:+.3e} cm^-2 -> U_c = {lev[name]:.4f} V")
    lev["S3a best (exp 1)"] = 0.286
    print(f"geometry: C_g = {CG_N/CM2:.1e} cm^-2/V, eps_r = {EPS_R}, d = {D_GATE/NM:.1f} nm (same as Ben Shalom)")
    devs = {}
    for name, L, LFP, kg in CALADO:
        devs[name] = LongDevice(L, D_GATE)
        d = devs[name]
        print(f"device {name}: L = {L/UM:.2f} um, grid {len(d.x)} x {len(d.z)}, {d.N} unknowns, {d.nsheet} sheet nodes")

    # ---------- validation (one): no contact step -> L_app = L
    val = []
    for name, L, LFP, kg in CALADO:
        d = devs[name]
        ph = []
        for kk in (kg * 0.99, kg * 1.01):
            ng = -kk ** 2 / np.pi
            Vg = ng * E / e1.CG + (-1) * np.sqrt(abs(ng) / KTF)   # exact uniform-sheet V_g for n = ng
            phi, n = ssolve(d, Vg, phi_inf(Vg))
            ph.append((kmid(d, n), phase(d, n)))
        la = (ph[1][1] - ph[0][1]) / (ph[1][0] - ph[0][0])
        val.append(dict(device=name, L_um=L / UM, Lapp_um=la / UM, rel_err=abs(la / L - 1)))
        print(f"  validation {name}: L_app = {la/UM:.8f} um vs L = {L/UM:.3f} um, rel err {abs(la/L-1):.2e}")
    vmax = max(r["rel_err"] for r in val)
    print(f"VALIDATION uniform sheet L_app = L: max rel err {vmax:.2e} -> {'PASS' if vmax < 1e-3 else 'FAIL'}")
    with open(os.path.join(HERE, "calado_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)

    # ---------- named contact levels
    rows = []
    for lname, Uc in lev.items():
        for name, L, LFP, kg in CALADO:
            d = devs[name]
            lp, xp = lapp_point(d, Uc, kg)
            lw, xa, xb = lapp_window(d, Uc)
            rows.append(dict(level=lname, U_c_V=Uc, n_c_cm2=KTF * Uc ** 2 / CM2, device=name, L_um=L / UM, LFP_um=LFP / UM,
                             Lapp_point_um=lp / UM, dev_point=lp / LFP - 1, x_pn_point_nm=xp / NM,
                             Lapp_window_um=lw / UM, dev_window=lw / LFP - 1, x_pn_k100_nm=xa / NM, x_pn_k217_nm=xb / NM))
            print("  {level:22s} U_c={U_c_V:.3f} V dev {device}: L_app point {Lapp_point_um:.4f} um ({dev_point:+.1%} vs L_FP), "
                  "window {Lapp_window_um:.4f} um ({dev_window:+.1%}); x_pn {x_pn_point_nm:.1f} nm (point), "
                  "{x_pn_k100_nm:.1f}/{x_pn_k217_nm:.1f} nm (k 100/217)".format(**rows[-1]))
    with open(os.path.join(HERE, "calado_lapp.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---------- one-U_c scan for the best joint fit to A and D (both readings)
    scan = []
    for Uc in np.geomspace(0.05, 1.5, 15):
        r = dict(U_c_V=Uc, n_c_cm2=KTF * Uc ** 2 / CM2)
        for name, L, LFP, kg in CALADO:
            d = devs[name]
            r[f"{name}_point_um"] = lapp_point(d, Uc, kg)[0] / UM
            r[f"{name}_window_um"] = lapp_window(d, Uc)[0] / UM
        for rd in ("point", "window"):
            r[f"maxdev_{rd}"] = max(abs(r[f"A_{rd}_um"] / 1.3 - 1), abs(r[f"D_{rd}_um"] / 0.8 - 1))
        scan.append(r)
        print("  scan U_c={U_c_V:.3f} V: A {A_point_um:.4f}/{A_window_um:.4f}, D {D_point_um:.4f}/{D_window_um:.4f} um; "
              "max dev point {maxdev_point:.1%}, window {maxdev_window:.1%}".format(**r))
    with open(os.path.join(HERE, "calado_uc_scan.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(scan[0])); w.writeheader(); w.writerows(scan)
    for rd in ("point", "window"):
        b = min(scan, key=lambda r: r[f"maxdev_{rd}"])
        print(f"BEST over scan ({rd}): U_c = {b['U_c_V']:.3f} V, A {b['A_'+rd+'_um']:.4f} um (1.3), D {b['D_'+rd+'_um']:.4f} um (0.8), "
              f"max |dev| {b['maxdev_'+rd]:.1%}")

    # ---------- profiles at Mo level and figure
    prof = []
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, L, LFP, kg in CALADO:
        d = devs[name]
        for kk in KWIN:
            Vg, n = solve_at_k(d, lev["Mo 4.60 (MoRe low)"], kk, None)
            for xx, nn in zip(d.xs, n):
                prof.append(dict(device=name, k_mid_um=kk * UM, Vg_V=Vg, x_nm=xx / NM, n_cm2=nn / CM2))
            ax[1].plot(d.xs / NM, n / CM2 / 1e12, label=f"{name}, k_mid {kk*UM:.0f} µm⁻¹ (Mo level)")
    with open(os.path.join(HERE, "calado_profiles.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prof[0])); w.writeheader(); w.writerows(prof)
    ax[1].axhline(0, c="k", lw=0.5); ax[1].set_xlim(0, 400); ax[1].set_ylim(-2, 4)
    ax[1].set_xlabel("x from contact (nm)"); ax[1].set_ylabel("n (10¹² cm⁻²)"); ax[1].legend(fontsize=7)
    ax[1].set_title("solved contact profiles, Calado geometry")
    a = ax[0]
    U = [r["U_c_V"] for r in scan]
    for name, LFP, col in (("A", 1.3, "C0"), ("D", 0.8, "C3")):
        a.semilogx(U, [r[f"{name}_point_um"] for r in scan], "-o", c=col, ms=3, label=f"{name} model, point")
        a.semilogx(U, [r[f"{name}_window_um"] for r in scan], "--", c=col, label=f"{name} model, window")
        a.axhline(LFP, c=col, lw=2, alpha=0.4, label=f"{name} Calado L_FP = {LFP} µm")
    for lname, Uc in lev.items():
        a.axvline(Uc, c="grey", lw=0.6, ls=":")
    a.set_xlabel("contact potential U_c (V)"); a.set_ylabel("Fourier length L_app (µm)"); a.legend(fontsize=7)
    a.set_title("I11 self-consistent Poisson–TF vs Calado 2015 (dotted: Nb/Mo/Re/S3a levels)", fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "tf_poisson_calado.png"), dpi=150)


if __name__ == "__main__":
    main()
