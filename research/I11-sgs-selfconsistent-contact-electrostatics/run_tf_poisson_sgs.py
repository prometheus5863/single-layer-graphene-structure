"""I11 experiment 1 (2026-12-17): self-consistent gate-screened Poisson + Thomas-Fermi
contact potential of an S-graphene-S junction, Ben Shalom 2016 geometry, vs the digitised
Supp. Fig. S3a pn spacing L*(dV_g) (I10, 12-15: the bias-period length equals L_pn exactly).

No tail-shape parameter: the density profile n(x) is whatever electrostatics gives.

Geometry (2D, x along the channel, z normal to the sheet; translation-invariant in y)
  * graphene sheet at z = 0, 0 < x < L, L = 0.25 um (lithographic, Ben Shalom S3).
  * edge contacts: metal fills x <= 0 and x >= L for z >= 0 (Dirichlet, potential U_c).
  * back gate at z = -d (Dirichlet, V_g measured from the far-field neutrality point),
    d = eps_r eps_0 / C_g with C_g = e * 5e10 cm^-2/V (S3 caption) and one uniform
    dielectric eps_r = 3.9 (hBN ~ SiO2; anisotropy and the hBN/SiO2 split ignored).
  * dielectric (same eps_r) also above the sheet up to z = H = 0.6 um, Neumann there and
    at the far x ends (x = -Xe, L + Xe, Xe = 0.4 um) under the contacts.
  * sheet charge sigma = -e n(phi), n = sgn(phi) (e phi)^2 / (pi hbar^2 v^2), v = 1e6 m/s,
    electrochemical potential 0 everywhere (zero bias, T = 0 Thomas-Fermi).
U_c is the contact potential such that the sheet next to the wall has the density
n_c = (e U_c)^2 / (pi hbar^2 v^2); the src W-rule level for Nb (W = 4.30 eV) gives
n_c = +1.58e13 cm^-2 (U_c = +0.464 V).  U_c is scanned (the one free parameter).

Numerics: node-centred finite volumes on a graded grid; the linear part is reduced exactly
onto the sheet nodes (Schur complement via one sparse LU, phi_sheet = a V_g + b U_c - G q),
then Newton on the sheet only.

Gate zero.  Two conventions are reported, since a 0.25 um device is never neutral in the
middle at the far-field CNP:
  (A) dV_g = V_g (far-field / parallel-plate neutrality, as I10 assumed);
  (B) dV_g = V_g - V_g,CNP(device), where V_g,CNP is the gate voltage at which the
      mid-channel density vanishes in the model (what an R(V_g) maximum would mark).

ONE validation: with U_c = phi_inf(V_g) (no contact step), the mid-channel density must
match the exact parallel-plate + quantum-capacitance relation
    e V_g = e^2 n / C_g + sgn(n) hbar v sqrt(pi |n|)      to < 1 %.

Outputs next to this file: tf_validation.csv, tf_uc_scan.csv, tf_profiles.csv,
tf_best_curves.csv, tf_poisson_sgs.png, run_tf_poisson_sgs.log (stdout)
"""
import csv, os, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import graphene_contact_doping_model as cdm  # noqa: E402  (src, unchanged)

E = 1.602176634e-19
HBAR = 1.054571817e-34
EPS0 = 8.8541878128e-12
VF = 1.0e6
UM, NM, CM2 = 1e-6, 1e-9, 1e4
KTF = E ** 2 / (np.pi * HBAR ** 2 * VF ** 2)   # n = KTF * phi^2 (phi in V), m^-2 V^-2

CG_N = 5e10 * CM2            # m^-2 per V (Ben Shalom S3 caption)
CG = E * CG_N                # F/m^2
EPS_R = 3.9
D_GATE = EPS_R * EPS0 / CG   # m
L_LITH = 0.25 * UM
W_NB = 4.30


def graded(a, b, hmin, hmax, growth, refine_a=True, refine_b=True):
    """1D grid from a to b, step hmin at refined ends growing geometrically to hmax."""
    def side(length):
        pts, h, s = [0.0], hmin, 0.0
        while s + h < length:
            s += h; pts.append(s); h = min(h * growth, hmax)
        return np.array(pts)
    length = b - a
    if refine_a and refine_b:
        half = side(length / 2)
        left = a + half
        right = b - half[::-1]
        g = np.unique(np.concatenate([left, right]))
    elif refine_a:
        g = np.concatenate([a + side(length), [b]])
    else:
        g = np.concatenate([[a], b - side(length)[::-1]])
    g = np.unique(np.round(g, 15))
    # merge points closer than hmin/4
    keep = [g[0]]
    for v in g[1:]:
        if v - keep[-1] > hmin / 4:
            keep.append(v)
    keep[-1] = g[-1]
    return np.array(keep)


class Device:
    def __init__(self, L, d, eps_r=EPS_R, Xe=0.4 * UM, H=0.6 * UM, hmin=0.25 * NM):
        self.L, self.d = L, d
        hx_max, hz_max = 3 * NM, 8 * NM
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
        assert abs(z[jz0]) < tol
        X, Z = np.meshgrid(x, z, indexing="ij")
        metal = ((X <= tol) | (X >= L - tol)) & (Z >= -tol)
        gate = np.zeros_like(metal); gate[:, 0] = True
        unknown = ~(metal | gate)
        idx = -np.ones((nx, nz), int); idx[unknown] = np.arange(unknown.sum())
        N = unknown.sum()
        # half-cell widths
        def widths(g):
            w = np.zeros(len(g))
            w[1:] += 0.5 * np.diff(g); w[:-1] += 0.5 * np.diff(g)
            return w
        wx, wz = widths(x), widths(z)
        rows, cols, vals = [], [], []
        bU = np.zeros(N); bV = np.zeros(N)   # RHS per unit U_c and V_g
        diag = np.zeros(N)
        for i in range(nx):
            for j in range(nz):
                k = idx[i, j]
                if k < 0:
                    continue
                for (ii, jj, h, w) in ((i - 1, j, x[i] - x[i - 1] if i > 0 else None, wz[j]),
                                       (i + 1, j, x[i + 1] - x[i] if i < nx - 1 else None, wz[j]),
                                       (i, j - 1, z[j] - z[j - 1] if j > 0 else None, wx[i]),
                                       (i, j + 1, z[j + 1] - z[j] if j < nz - 1 else None, wx[i])):
                    if h is None:
                        continue          # Neumann
                    c = eps * w / h
                    diag[k] += c
                    kk = idx[ii, jj]
                    if kk >= 0:
                        rows.append(k); cols.append(kk); vals.append(-c)
                    elif metal[ii, jj]:
                        bU[k] += c
                    else:
                        bV[k] += c
        rows += list(range(N)); cols += list(range(N)); vals += list(diag)
        K = sp.csc_matrix((vals, (rows, cols)), shape=(N, N))
        lu = spla.splu(K)
        sheet_i = np.array([i for i in range(nx) if idx[i, jz0] >= 0])
        self.xs = x[sheet_i]
        self.dxs = wx[sheet_i]
        ks = idx[sheet_i, jz0]
        self.a = lu.solve(bV)[ks]          # sheet potential per volt of V_g, no sheet charge
        self.b = lu.solve(bU)[ks]
        Eye = np.zeros((N, len(ks))); Eye[ks, np.arange(len(ks))] = 1.0
        self.G = lu.solve(Eye)[ks, :]      # V per (C/m) of line charge injected at node
        self.N, self.nsheet = N, len(ks)

    def solve(self, Vg, Uc, phi0=None):
        """K phi = bc - e n(phi) dx  ->  phi = a Vg + b Uc - G (e KTF sgn(phi) phi^2 dx)."""
        base = self.a * Vg + self.b * Uc
        W = self.G * (E * KTF * self.dxs)[None, :]
        phi = base.copy() if phi0 is None else phi0.copy()
        for it in range(200):
            nphi = np.sign(phi) * phi ** 2
            F = phi - base + W @ nphi
            J = np.eye(self.nsheet) + W * (2 * np.abs(phi))[None, :]
            step = np.linalg.solve(J, -F)
            # damp large steps
            s = min(1.0, 0.2 / max(np.max(np.abs(step)), 1e-30))
            phi = phi + s * step
            if np.max(np.abs(step)) < 1e-12:
                break
        else:
            raise RuntimeError("Newton did not converge")
        return phi, KTF * np.sign(phi) * phi ** 2

    def mid_density(self, n):
        return float(np.interp(self.L / 2, self.xs, n))

    def x_pn(self, n):
        """first sign change of n from the left contact (p branch: n_c > 0, mid < 0)."""
        if self.mid_density(n) >= 0:
            return np.nan
        half = self.xs <= self.L / 2
        xs, nn = self.xs[half], n[half]
        k = np.where((nn[:-1] > 0) & (nn[1:] <= 0))[0]
        if len(k) == 0:
            return 0.0
        k = k[0]
        return float(xs[k] + (xs[k + 1] - xs[k]) * nn[k] / (nn[k] - nn[k + 1]))

    def L_pn(self, n):
        xp = self.x_pn(n)
        return 0.0 if not np.isfinite(xp) else self.L - 2 * xp


def phi_inf(Vg):
    """exact uniform sheet: e Vg = e^2 n / C_g + e phi, n = KTF sgn(phi) phi^2."""
    f = lambda p: Vg - E * KTF * np.sign(p) * p ** 2 / CG - p
    return brentq(f, -5, 5, xtol=1e-15)


def load_s3a():
    path = os.path.join(HERE, "..", "I10-sgs-fp-cavity-contact-tail", "benshalom2016_figS3a_digitised.csv")
    rows = [r for r in csv.reader(open(path)) if r and not r[0].startswith("#")][1:]
    dV = np.array([float(r[0]) for r in rows])
    Ls = np.array([float(r[1]) for r in rows]) * UM
    sig = np.array([max(float(r[2]) if r[2] else 0.0, 0.005) for r in rows]) * UM
    return dV, Ls, sig


def main():
    n_c_nb = float(cdm.contact_edge_carrier_density(W_NB))
    U_nb = np.sqrt(n_c_nb / KTF)
    print(f"geometry: L = {L_LITH/UM:.3f} um, C_g = {CG_N/CM2:.2e} cm^-2/V, eps_r = {EPS_R}, d = {D_GATE/NM:.1f} nm")
    print(f"src W-rule Nb (W = {W_NB} eV): n_c = {n_c_nb/CM2:+.3e} cm^-2 -> U_c = {U_nb:.4f} V")
    dev = Device(L_LITH, D_GATE)
    print(f"grid: {len(dev.x)} x {len(dev.z)}, {dev.N} unknowns, {dev.nsheet} sheet nodes, min dx = {np.min(np.diff(dev.xs))/NM:.3f} nm")

    # ---------------- validation: no contact step
    val = []
    for Vg in (-13.7, -5.1, -0.4, 3.0):
        pinf = phi_inf(Vg)
        phi, n = dev.solve(Vg, pinf)
        n_exact = KTF * np.sign(pinf) * pinf ** 2
        nm = dev.mid_density(n)
        val.append(dict(Vg_V=Vg, U_c_V=pinf, n_mid_cm2=nm / CM2, n_exact_cm2=n_exact / CM2, rel_err=abs(nm / n_exact - 1),
                        max_rel_dev_along_sheet=float(np.max(np.abs(n / n_exact - 1)))))
    vmax = max(r["rel_err"] for r in val)
    for r in val:
        print("  validation Vg={Vg_V:+6.1f} V  n_mid={n_mid_cm2:+.5e}  exact={n_exact_cm2:+.5e}  rel err {rel_err:.2e}".format(**r))
    print(f"VALIDATION mid-channel n vs parallel-plate + quantum capacitance: max rel err {vmax:.2e} -> {'PASS' if vmax < 1e-2 else 'FAIL'}")
    with open(os.path.join(HERE, "tf_validation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)

    dV, Ls, sig = load_s3a()

    def device_cnp(Uc):
        g = lambda Vg: dev.mid_density(dev.solve(Vg, Uc)[1])
        lo = -40.0
        if g(lo) > 0:
            return np.nan
        return brentq(g, lo, 0.0, xtol=1e-6)

    def curve(Uc, conv):
        off = 0.0 if conv == "A" else device_cnp(Uc)
        out = []
        for v in dV:
            phi, n = dev.solve(v + off, Uc)
            out.append(dev.L_pn(n))
        return np.array(out), off

    def stats(m):
        chi2 = float(np.sum(((m - Ls) / sig) ** 2))
        rms = float(np.sqrt(np.mean(((m - Ls) / L_LITH) ** 2)))
        return chi2, rms

    scan = []
    Ucs = np.concatenate([np.geomspace(0.02, 0.464, 16), [U_nb], np.geomspace(0.5, 1.2, 5)])
    Ucs = np.unique(np.round(Ucs, 6))
    for Uc in Ucs:
        for conv in ("A", "B"):
            m, off = curve(Uc, conv)
            chi2, rms = stats(m)
            scan.append(dict(U_c_V=Uc, n_c_equiv_cm2=KTF * Uc ** 2 / CM2, gate_zero=conv, Vg_CNP_device_V=off if conv == "B" else np.nan,
                             chi2=chi2, rms_Lstar_over_L=rms, open_points=int(np.sum(m > 0))))
            print("  U_c={U_c_V:.4f} V n_c={n_c_equiv_cm2:.2e} conv {gate_zero} CNPdev={Vg_CNP_device_V:7.2f} V chi2={chi2:10.1f} RMS={rms_Lstar_over_L:.4f} open {open_points}/10".format(**scan[-1]))
    with open(os.path.join(HERE, "tf_uc_scan.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(scan[0])); w.writeheader(); w.writerows(scan)

    best = {}
    for conv in ("A", "B"):
        r = minimize_scalar(lambda lu: stats(curve(np.exp(lu), conv)[0])[0], bounds=(np.log(0.02), np.log(1.2)),
                            method="bounded", options={"xatol": 1e-4})
        Uc = float(np.exp(r.x)); m, off = curve(Uc, conv); chi2, rms = stats(m)
        mn, offn = curve(U_nb, conv); chi2n, rmsn = stats(mn)
        best[conv] = dict(U_c=Uc, off=off, m=m, chi2=chi2, rms=rms, chi2_nb=chi2n, rms_nb=rmsn, m_nb=mn, off_nb=offn)
        print(f"BEST conv {conv}: U_c = {Uc:.4f} V (n_c = {KTF*Uc**2/CM2:.3e} cm^-2, {Uc/U_nb:.2f}x src-Nb U_c, "
              f"{KTF*Uc**2/n_c_nb:.2f}x n_c), chi2 = {chi2:.1f}, AIC = {chi2+2:.1f}, RMS(L*/L) = {rms:.4f}; "
              f"at src-Nb U_c: chi2 = {chi2n:.1f}, RMS = {rmsn:.4f}" + (f", device CNP {off:.2f} V (best) / {offn:.2f} V (Nb)" if conv == "B" else ""))

    # effective decay length of the solved tail (best conv B) for comparison with I10's lambda
    Uc = best["B"]["U_c"]; phi, n = dev.solve(-5.1 + best["B"]["off"], Uc)
    prof_rows = []
    for v in (-13.7, -5.1, -0.4):
        for conv in ("A", "B"):
            for tag, U in (("best", best[conv]["U_c"]), ("srcNb", U_nb)):
                off = best[conv]["off"] if tag == "best" else best[conv]["off_nb"]
                if conv == "A":
                    off = 0.0
                phi, n = dev.solve(v + off, U)
                for xx, nn in zip(dev.xs, n):
                    prof_rows.append(dict(dVg_V=v, gate_zero=conv, U_c=tag, U_c_V=U, x_nm=xx / NM, n_cm2=nn / CM2))
    with open(os.path.join(HERE, "tf_profiles.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prof_rows[0])); w.writeheader(); w.writerows(prof_rows)

    # far-tail exponent diagnostic: d ln(n - n_mid)/d ln x on 20-80 nm, conv B best, dV = -5.1 V
    v = -5.1; phi, n = dev.solve(v + best["B"]["off"], best["B"]["U_c"])
    nmid = dev.mid_density(n)
    sel = (dev.xs > 20 * NM) & (dev.xs < 80 * NM) & (n - nmid > 0)
    pexp = -np.polyfit(np.log(dev.xs[sel]), np.log(n[sel] - nmid), 1)[0]
    print(f"diagnostic: local decay exponent of n(x) - n_mid over 20-80 nm (conv B best, dV = -5.1 V): p = {pexp:.2f}")

    with open(os.path.join(HERE, "tf_best_curves.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dVg_V", "Lstar_data_um", "err_um", "A_best_um", "A_srcNb_um", "B_best_um", "B_srcNb_um"])
        for i in range(len(dV)):
            w.writerow([dV[i], Ls[i] / UM, sig[i] / UM, best["A"]["m"][i] / UM, best["A"]["m_nb"][i] / UM,
                        best["B"]["m"][i] / UM, best["B"]["m_nb"][i] / UM])

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = ax[0]
    a.errorbar(dV, Ls / UM, yerr=np.where(sig > 0.0051 * UM, sig, 0) / UM, fmt="s", mfc="none", color="crimson",
               label="Ben Shalom 2016 Fig. S3a (digitised)")
    for conv, col in (("A", "C0"), ("B", "C2")):
        bb = best[conv]
        a.plot(dV, bb["m"] / UM, "-o", color=col, ms=3,
               label=f"gate zero {conv}, best U_c={bb['U_c']:.3f} V, RMS {bb['rms']:.3f}")
        a.plot(dV, bb["m_nb"] / UM, "--", color=col, lw=1, label=f"gate zero {conv}, src-Nb U_c={U_nb:.3f} V, RMS {bb['rms_nb']:.3f}")
    a.set_xlabel("ΔV_g (V)"); a.set_ylabel("L* = pn spacing (µm)"); a.set_ylim(0, 0.27); a.legend(fontsize=7)
    a.set_title("self-consistent Poisson–TF, L = 0.25 µm, d = %.0f nm" % (D_GATE / NM))
    a = ax[1]
    for v, ls in ((-13.7, "-"), (-5.1, "--"), (-0.4, ":")):
        phi, n = dev.solve(v + best["B"]["off"], best["B"]["U_c"])
        a.plot(dev.xs / NM, n / CM2 / 1e12, ls, color="C2", label=f"ΔV_g = {v} V (B, best)")
    a.axhline(0, color="k", lw=0.5); a.set_xlim(0, L_LITH / NM); a.set_ylim(-1.0, 3.0)
    a.set_xlabel("x (nm)"); a.set_ylabel("n (10¹² cm⁻²)"); a.legend(fontsize=7); a.set_title("solved density profiles")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "tf_poisson_sgs.png"), dpi=150)


if __name__ == "__main__":
    main()
