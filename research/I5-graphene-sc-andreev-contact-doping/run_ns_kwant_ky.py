"""I5 experiment 1 (2026-12-10): k_y-resolved monolayer-graphene NS junction in Kwant.

Honeycomb tight-binding BdG (t = 1, lattice constant a = 1), periodic along y
(period sqrt(3), wraparound -> parameter k_y), interface normal to x (armchair
direction, both valleys project onto k_y = 0, so k_y = 0 is normal incidence).
Left lead: normal graphene at Fermi level mu_N (e/h conservation law).
Right lead: heavily doped superconductor, mu_S = U0, pair potential Delta.
The on-site potential takes an optional exponential tail
    U(x) = U0 * exp((x - x_I)/lam)  for x < x_I   (I1/I2 contact-doping form)
so the same builder serves the later doping-profile sweep; today lam = 0.

ONE validation (FORGE first experiment): normal incidence (k_y = 0), clean step
(lam = 0), eV < Delta, U0 >> mu_N  ->  R_A = 1 (Beenakker 2006, PRL 97 067007).

Outputs: ns_ky_validation.csv, ns_ky_RA_map.csv, ns_ky_RA.png
No src/ model is used: the contact profile enters only in later experiments.
"""
import csv, sys
import numpy as np
import kwant
import kwant.wraparound
import warnings
warnings.filterwarnings("ignore", message="MUMPS")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

tau_x = np.array([[0, 1], [1, 0]])
tau_z = np.array([[1, 0], [0, -1]])
lat = kwant.lattice.honeycomb(a=1.0, norbs=2)
A, B = lat.sublattices
VY = lat.vec((-1, 2))      # (0, sqrt3)
VX = lat.vec((1, 0))       # (1, 0)
VF = np.sqrt(3) / 2        # hbar v_F in units t*a
L = 40                     # scattering region length (sites along x)
X_I = 20.0                 # interface position


def U_of_x(x, p):
    """Step U0 at X_I, rounded over p.w lattice constants (w << Fermi wavelength
    on the N side, w >> a so the armchair interface does not scatter K <-> K';
    lam > 0 adds the exponential contact-doping tail on the N side)."""
    if p.lam > 0 and x < X_I:
        return p.U0 * np.exp((x - X_I) / p.lam)
    if p.w <= 0:
        return p.U0 if x >= X_I else 0.0
    return 0.5 * p.U0 * (1 + np.tanh((x - X_I) / p.w))


def onsite(site, p):
    x = site.pos[0]
    mu = p.mu_N + U_of_x(x, p)
    d = p.Delta if x >= X_I else 0.0
    return -mu * tau_z + d * tau_x


def hop(s1, s2, p):
    return -1.0 * tau_z


def build():
    sym = kwant.TranslationalSymmetry(VY)
    syst = kwant.Builder(sym)
    syst[lat.shape(lambda pos: 0 <= pos[0] < L, (0, 0))] = onsite
    syst[lat.neighbors()] = hop
    # normal lead (left)
    lsym = kwant.TranslationalSymmetry(-VX, VY)
    lead_n = kwant.Builder(lsym)
    lead_n[lat.shape(lambda pos: True, (0, 0))] = lambda s, p: -p.mu_N * tau_z
    lead_n[lat.neighbors()] = hop
    # superconducting lead (right)
    rsym = kwant.TranslationalSymmetry(VX, VY)
    lead_s = kwant.Builder(rsym)
    lead_s[lat.shape(lambda pos: True, (0, 0))] = lambda s, p: -(p.mu_N + p.U0) * tau_z + p.Delta * tau_x
    lead_s[lat.neighbors()] = hop
    fs = kwant.wraparound.wraparound(syst, coordinate_names="y")
    fs.attach_lead(kwant.wraparound.wraparound(lead_n, keep=0))
    fs.attach_lead(kwant.wraparound.wraparound(lead_s, keep=0))
    return fs.finalized()


class P:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def reflect(fsys, E, ky, p):
    """Return (N_e, R_ee, R_he) for electrons incident from the normal lead.

    The normal lead Hamiltonian commutes with tau_z, so at E != 0 every
    propagating mode is pure electron or pure hole; modes are classified by
    their electron weight (wraparound drops Kwant's conservation_law, so the
    e/h split is done by hand)."""
    s = kwant.smatrix(fsys, E, params=dict(p=p, k_y=ky * np.sqrt(3)))
    wf = s.lead_info[0].wave_functions
    nin = wf.shape[1] // 2
    we = np.sum(np.abs(wf[0::2, :]) ** 2, axis=0) / np.sum(np.abs(wf) ** 2, axis=0)
    if np.any((we > 1e-6) & (we < 1 - 1e-6)):
        raise RuntimeError("mixed e/h mode in normal lead (use E != 0)")
    e_in = np.where(we[:nin] > 0.5)[0]
    e_out = np.where(we[nin:] > 0.5)[0]
    h_out = np.where(we[nin:] < 0.5)[0]
    S = s.submatrix(0, 0)
    if len(e_in) == 0:
        return 0, 0.0, 0.0
    T = np.abs(S) ** 2
    return len(e_in), T[np.ix_(e_out, e_in)].sum(), T[np.ix_(h_out, e_in)].sum()


def main(out):
    fsys = build()
    Delta, U0, W = 0.02, 0.5, 3.0
    rows = []
    # --- validation: k_y = 0, lam = 0, E < Delta, mu_N >> Delta and mu_N < Delta
    worst = 0.0
    for mu_N in (0.1, 0.2):
        p = P(mu_N=mu_N, U0=U0, Delta=Delta, lam=0.0, w=W)
        for E in (0.1 * Delta, 0.25 * Delta, 0.5 * Delta, 0.75 * Delta):
            ne, ree, rhe = reflect(fsys, E, 0.0, p)
            ra = rhe / ne
            worst = max(worst, abs(1 - ra))
            rows.append(dict(w=W, mu_N=mu_N, E_over_Delta=E / Delta, N_e=ne, R_ee=ree, R_he=rhe, R_A_per_mode=ra))
    with open(f"{out}/ns_ky_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    # diagnostic only (not the validation): atomically abrupt step, same points
    diag = []
    for mu_N in (0.1, 0.2):
        for D in (Delta, 0.0):
            p = P(mu_N=mu_N, U0=U0, Delta=D, lam=0.0, w=0.0)
            ne, ree, rhe = reflect(fsys, 0.5 * Delta, 0.0, p)
            diag.append(dict(w=0.0, mu_N=mu_N, Delta=D, E=0.5 * Delta, R_N_per_mode=ree / ne, R_A_per_mode=rhe / ne))
            print("  diagnostic abrupt step:", diag[-1])
    with open(f"{out}/ns_ky_abrupt_step_diagnostic.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(diag[0]))
        w.writeheader(); w.writerows(diag)
    status = "PASS" if worst < 1e-2 else "FAIL"
    print(f"VALIDATION k_y=0, lam=0, w={W}, U0={U0}, Delta={Delta}: max|1-R_A| = {worst:.2e} -> {status}")
    for r in rows:
        print("  ", r)

    # --- result: k_y-resolved R_A (retro regime mu_N >> Delta and specular regime mu_N < E < Delta)
    cases = [("retro", 0.10, 0.5 * Delta), ("specular", 0.25 * Delta, 0.75 * Delta)]
    mp = []
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
    for i, (name, mu_N, E) in enumerate(cases):
        p = P(mu_N=mu_N, U0=U0, Delta=Delta, lam=0.0, w=W)
        ke = (mu_N + E) / VF
        kh = abs(mu_N - E) / VF
        kys = np.linspace(-1.2 * ke, 1.2 * ke, 121)
        ra, rn = [], []
        for ky in kys:
            ne, ree, rhe = reflect(fsys, E, ky, p)
            a = rhe / ne if ne else np.nan
            b = ree / ne if ne else np.nan
            ra.append(a); rn.append(b)
            mp.append(dict(case=name, mu_N=mu_N, E=E, k_y=ky, k_e=ke, k_h=kh, N_e=ne, R_A=a, R_N=b))
        ax[i].plot(kys / ke, ra, label="R_A (e->h)")
        ax[i].plot(kys / ke, rn, label="R_N (e->e)")
        ax[i].axvline(kh / ke, ls=":", c="k"); ax[i].axvline(-kh / ke, ls=":", c="k")
        ax[i].set_title(f"{name}: mu_N={mu_N/Delta:.2g} Delta, E={E/Delta:.2g} Delta")
        ax[i].set_xlabel("k_y / k_e"); ax[i].set_ylim(-0.05, 1.05)
        ra = np.array(ra); m_in = np.abs(kys) < 0.95 * kh; m_out = (np.abs(kys) > 1.05 * kh) & (np.abs(kys) < 0.95 * ke)
        print(f"{name}: mean R_A inside |k_y|<k_h = {np.nanmean(ra[m_in]):.3f}; max R_A for k_h<|k_y|<k_e = {np.nanmax(ra[m_out]) if m_out.any() else float('nan'):.2e}")
    ax[0].set_ylabel("probability per incident mode"); ax[0].legend(fontsize=8)
    fig.suptitle("I5 exp 1: monolayer graphene NS (Kwant BdG, armchair interface, step w=3a, U0=25 Delta)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{out}/ns_ky_RA.png", dpi=150)
    with open(f"{out}/ns_ky_RA_map.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(mp[0]))
        w.writeheader(); w.writerows(mp)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
