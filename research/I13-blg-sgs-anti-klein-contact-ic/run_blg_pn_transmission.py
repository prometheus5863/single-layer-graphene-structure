"""I13 experiment 1 (2026-12-29): 4-band Bernal-bilayer (gamma0, gamma1) transmission through a
piecewise-constant potential profile at fixed k_y and E, by a numerically stable scattering-matrix
(Redheffer) composition; then the anti-Klein -> Klein crossover of a smooth symmetric pn junction,
bilayer vs monolayer, at the same carrier density.

Model (no gamma3, no layer asymmetry; both layers see the same V(x), flagged in the RESULT):
  basis (A1, B1, A2, B2), dimer B1-A2 coupled by gamma1; pi = hbar v (k_x + i k_y), k_x -> -i d/dx
  H = [[V, pi^+, 0, 0], [pi, V, g1, 0], [0, g1, V, pi^+], [0, 0, pi, V]]
  H psi = E psi rewritten as d psi / dx = M psi with a = (E - V)/(hbar v), g = g1/(hbar v):
     A1' =  k_y A1 + i a B1 - i g A2
     B1' =  i a A1 - k_y B1
     A2' =  k_y A2 + i a B2
     B2' = -i g B1 + i a A2 - k_y B2
  (g = 0 reduces to the I12 monolayer matrix [[k_y, i a], [i a, -k_y]] per layer.)
  x-current operator v * blockdiag(sigma_x, sigma_x).  Modes in each slab from eig(M); right-going =
  propagating with positive flux, or evanescent with Re(lambda) < 0.  Propagating modes are flux
  normalised, so T = sum |t_ij|^2 over propagating channels.  Interfaces: psi continuous.
  Slabs are composed by the Redheffer star product with every exponential bounded by 1, so thick
  evanescent regions (kappa d >> 1) are stable, unlike the plain 4x4 transfer-matrix product.

Monolayer comparison: the I12 2x2 Dirac matrix (research/I12-.../run_ic_short_junction.py; only its
constants are imported) run through the same S-matrix composition with a p-type right lead. I12's
transmission() is not used: it puts both leads at +eps_lead, and its plain transfer-matrix product loses
digits across wide evanescent regions (seen here at k_F w ~ 50).

ONE validation (Katsnelson, Novoselov & Geim, Nat. Phys. 2, 620 (2006), doi:10.1038/nphys384):
sharp symmetric step, electron (E - V = +eps0) -> hole (E - V = -eps0), normal incidence k_y = 0
-> T = 0 (anti-Klein).  Criterion: T < 1e-8 at eps0 = 0.01, 0.034, 0.1, 0.2 eV (all < gamma1).

Outputs next to this file: blg_validation.csv, blg_pn_crossover.csv, blg_pn_Tky.csv,
blg_pn_transmission.png, run_blg_pn_transmission.log (stdout)
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "I12-sgs-supercurrent-pn-asymmetry"))
import run_ic_short_junction as ml  # noqa: E402  (I12 monolayer transfer matrix, unchanged)

HBV = ml.HBV / ml.E * 1e9        # eV nm (hbar * v_F, v_F = 1e6 m/s as in I11/I12)
G1 = 0.381                        # eV, gamma1 (McCann & Koshino, Rep. Prog. Phys. 76, 056503 (2013))
JX = np.kron(np.eye(2), np.array([[0, 1], [1, 0]])).astype(complex)
TINY = 1e-9                       # eV; keeps M diagonalisable where E - V = 0 exactly


def mmat(eps, ky, g1=G1):
    """batched M (nk,4,4) for one slab: eps = E - V in eV, ky in nm^-1 (array)."""
    eps = eps if abs(eps) > TINY else TINY
    a, g = eps / HBV, g1 / HBV
    nk = len(ky)
    M = np.zeros((nk, 4, 4), complex)
    M[:, 0, 0] = ky; M[:, 0, 1] = 1j * a; M[:, 0, 2] = -1j * g
    M[:, 1, 0] = 1j * a; M[:, 1, 1] = -ky
    M[:, 2, 2] = ky; M[:, 2, 3] = 1j * a
    M[:, 3, 1] = -1j * g; M[:, 3, 2] = 1j * a; M[:, 3, 3] = -ky
    return M


def mmat_ml(eps, ky):
    """batched 2x2 monolayer M (the I12 matrix [[k_y, i a], [i a, -k_y]])."""
    eps = eps if abs(eps) > TINY else TINY
    a = eps / HBV
    M = np.zeros((len(ky), 2, 2), complex)
    M[:, 0, 0] = ky; M[:, 0, 1] = 1j * a; M[:, 1, 0] = 1j * a; M[:, 1, 1] = -ky
    return M


def modes(eps, ky, g1=G1, mono=False):
    """returns (U_R, lam_R, U_L, lam_L, prop_R, prop_L): 2 right + 2 left modes (BLG) or 1 + 1 (mono)."""
    lam, U = np.linalg.eig(mmat_ml(eps, ky) if mono else mmat(eps, ky, g1))
    J = JX[:2, :2] if mono else JX
    h = 1 if mono else 2
    flux = np.real(np.einsum("kim,ij,kjm->km", U.conj(), J, U))
    scale = np.abs(lam).max(axis=1, keepdims=True) + 1e-30
    prop = np.abs(lam.real) < 1e-7 * scale
    right = np.where(prop, flux > 0, lam.real < 0)
    if not np.all(right.sum(axis=1) == h):
        raise RuntimeError("mode classification failed (right-going count != half)")
    # flux-normalise propagating modes, unit-normalise evanescent ones
    nrm = np.where(prop, np.sqrt(np.abs(flux) + 1e-300), np.linalg.norm(U, axis=1))
    U = U / nrm[:, None, :]
    order = np.argsort(~right, axis=1, kind="stable")      # right-going first
    take = lambda A: np.take_along_axis(A, order, axis=1)
    lam_s, prop_s = take(lam), take(prop)
    U_s = np.take_along_axis(U, order[:, None, :].repeat(2 * h, axis=1), axis=2)
    return U_s[:, :, :h], lam_s[:, :h], U_s[:, :, h:], lam_s[:, h:], prop_s[:, :h], prop_s[:, h:]


def star(A, B):
    """Redheffer star product of block S-matrices given as tuples (S11, S12, S21, S22), batched."""
    A11, A12, A21, A22 = A
    B11, B12, B21, B22 = B
    I = np.eye(A11.shape[-1])[None]
    D1 = np.linalg.inv(I - B11 @ A22)
    D2 = np.linalg.inv(I - A22 @ B11)
    return (A11 + A12 @ D1 @ B11 @ A21, A12 @ D1 @ B12, B21 @ D2 @ A21, B22 + B21 @ D2 @ A22 @ B12)


def interface(ma, mb):
    UaR, _, UaL, _, _, _ = ma
    UbR, _, UbL, _, _, _ = mb
    h = UaR.shape[2]
    X = np.concatenate([-UaL, UbR], axis=2)
    Y = np.concatenate([UaR, -UbL], axis=2)
    S = np.linalg.solve(X, Y)
    return (S[:, :h, :h], S[:, :h, h:], S[:, h:, :h], S[:, h:, h:])


def propagate(m, d):
    _, lR, _, lL, _, _ = m
    nk, h = lR.shape
    Z = np.zeros((nk, h, h), complex)
    PR = np.zeros((nk, h, h), complex); PL = np.zeros((nk, h, h), complex)
    idx = np.arange(h)
    PR[:, idx, idx] = np.exp(lR * d)
    PL[:, idx, idx] = np.exp(-lL * d)
    return (Z, PL, PR, Z.copy())


def transmission_blg(eps_slabs, widths, eps_left, eps_right, ky, g1=G1, mono=False):
    """total transmission (sum over propagating in/out channels) for each ky; eps in eV, widths in nm.
    mono=True runs the same S-matrix composition on the 2x2 monolayer Dirac matrix."""
    ky = np.asarray(ky, float)
    mprev = modes(eps_left, ky, g1, mono)
    mL = mprev
    S = None
    for e_j, d in zip(eps_slabs, widths):
        m = modes(e_j, ky, g1, mono)
        step = star(interface(mprev, m), propagate(m, d))
        S = step if S is None else star(S, step)
        mprev = m
    mR = modes(eps_right, ky, g1, mono)
    last = interface(mprev, mR)
    S = last if S is None else star(S, last)
    t = S[2]
    pin = mL[4]       # propagating incoming (right-going in left lead)
    pout = mR[4]      # propagating outgoing (right-going in right lead)
    w = (pout[:, :, None] & pin[:, None, :]).astype(float)
    return np.sum(np.abs(t) ** 2 * w, axis=(1, 2)), pin.sum(axis=1)


def eps_blg(n_nm2):
    """|E - V| (eV) for bilayer density |n| (nm^-2), low-energy band: n = k^2/pi, (hbar v k)^2 = eps(eps+g1)."""
    k2hv = np.pi * abs(n_nm2) * HBV ** 2
    return 0.5 * (-G1 + np.sqrt(G1 ** 2 + 4 * k2hv))


def linear_pn(eps0, w, dx=0.25):
    """symmetric linear pn: E - V from +eps0 to -eps0 over width w (nm); slab midpoints."""
    if w <= 0:
        return [], []
    n = max(1, int(np.ceil(w / dx)))
    xm = (np.arange(n) + 0.5) / n
    return list(eps0 * (1 - 2 * xm)), [w / n] * n


def main():
    # ---------------- validation: sharp symmetric step, k_y = 0
    val = []
    ky0 = np.array([0.0])
    for e0 in (0.01, 0.034, 0.1, 0.2):
        T, nin = transmission_blg([], [], e0, -e0, ky0)
        val.append(dict(eps0_eV=e0, ky_nm=0.0, T=float(T[0]), n_prop_in=int(nin[0]), criterion=1e-8, passed=bool(T[0] < 1e-8)))
        print(f"VALIDATION sharp BLG step +{e0} -> -{e0} eV, k_y = 0: T = {T[0]:.3e} (prop. channels in: {nin[0]}) -> {'PASS' if T[0] < 1e-8 else 'FAIL'}")
    allpass = all(v["passed"] for v in val)
    print(f"VALIDATION overall: {'PASS' if allpass else 'FAIL'} (Katsnelson 2006 anti-Klein, T < 1e-8)")
    with open(os.path.join(HERE, "blg_validation.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(val[0])); wr.writeheader(); wr.writerows(val)
    # non-validation sanity: current conservation T + R = 1 is implied; check unitarity-free quantity
    T1, _ = transmission_blg([], [], 0.034, 0.034, np.linspace(0, 0.1, 5))
    print(f"  check (not validation): uniform sheet T = {np.round(T1, 10).tolist()} (expect 1 for open channels)")

    # ---------------- smooth symmetric pn junction, n = +-n0, BLG vs ML, width sweep
    rows, tky = [], []
    for n12 in (0.5, 1.0, 3.0):
        n_nm2 = n12 * 1e12 * 1e-14
        eb = float(eps_blg(n_nm2))
        em = HBV * np.sqrt(np.pi * n_nm2)
        kF = np.sqrt(np.pi * n_nm2)                          # same k_F for both (g = 4)
        ky = np.linspace(0.0, kF * (1 - 1e-6), 801)
        for w in (0, 2, 5, 10, 20, 40, 80, 160):
            es, ws = linear_pn(eb, w)
            Tb, _ = transmission_blg(es, ws, eb, -eb, ky)
            esm = [em * (1 - 2 * (i + 0.5) / len(es)) for i in range(len(es))]
            Tm, _ = transmission_blg(esm, ws, em, -em, ky, mono=True)
            gb = float(ml.trap(Tb, ky) / kF); gm = float(ml.trap(Tm, ky) / kF)
            rows.append(dict(n_1e12_cm2=n12, kF_nm=kF, eps_blg_eV=eb, eps_ml_eV=em, w_nm=w, kF_w=kF * w,
                             T0_blg=float(Tb[0]), T0_ml=float(Tm[0]), G_over_Gball_blg=gb, G_over_Gball_ml=gm,
                             ky_halfwidth_blg_over_kF=halfwidth(Tb, ky) / kF, ky_halfwidth_ml_over_kF=halfwidth(Tm, ky) / kF))
            r = rows[-1]
            print(f"  n={n12}e12 w={w:4d} nm kFw={kF*w:6.1f}: T(0) BLG {r['T0_blg']:.3e} ML {r['T0_ml']:.4f} | "
                  f"G/Gball BLG {gb:.4f} ML {gm:.4f} | ky FWHM/kF BLG {r['ky_halfwidth_blg_over_kF']:.3f} ML {r['ky_halfwidth_ml_over_kF']:.3f}")
            if n12 == 1.0:
                for k_, a_, b_ in zip(ky[::20], Tb[::20], Tm[::20]):
                    tky.append(dict(n_1e12_cm2=n12, w_nm=w, ky_over_kF=k_ / kF, T_blg=a_, T_ml=b_))
    with open(os.path.join(HERE, "blg_pn_crossover.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    with open(os.path.join(HERE, "blg_pn_Tky.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(tky[0])); wr.writeheader(); wr.writerows(tky)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for w, c in zip((0, 10, 40, 160), ("k", "C0", "C1", "C3")):
        sel = [t for t in tky if t["w_nm"] == w]
        x = [t["ky_over_kF"] for t in sel]
        ax[0].plot(x, [t["T_blg"] for t in sel], c=c, label=f"BLG w={w} nm")
        ax[0].plot(x, [t["T_ml"] for t in sel], c=c, ls="--", label=f"ML w={w} nm")
    ax[0].set_xlabel("k_y / k_F"); ax[0].set_ylabel("T"); ax[0].set_title("symmetric pn, |n| = 1e12 cm$^{-2}$"); ax[0].legend(fontsize=7)
    for n12, c in zip((0.5, 1.0, 3.0), ("C0", "C1", "C2")):
        sel = [r for r in rows if r["n_1e12_cm2"] == n12 and r["w_nm"] > 0]
        ax[1].loglog([r["kF_w"] for r in sel], [r["G_over_Gball_blg"] for r in sel], "o-", c=c, label=f"BLG {n12}e12")
        ax[1].loglog([r["kF_w"] for r in sel], [r["G_over_Gball_ml"] for r in sel], "s--", c=c, label=f"ML {n12}e12")
    ax[1].set_xlabel("k_F w"); ax[1].set_ylabel("G_pn / G_ballistic"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "blg_pn_transmission.png"), dpi=130)


def halfwidth(T, ky):
    if T.max() <= 0:
        return 0.0
    above = ky[T >= 0.5 * T.max()]
    return float(above.max() - above.min()) if len(above) else 0.0


if __name__ == "__main__":
    main()
