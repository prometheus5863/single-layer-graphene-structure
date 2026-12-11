"""I5 experiment 2 (2026-12-11): lambda sweep of the k_y-integrated G_NS(eV)/G_N
for a monolayer-graphene / superconductor contact whose under-contact Fermi level
is set by the I1/I2 work-function rule (src/graphene_contact_doping_model.py,
imported unchanged).

Model (same lattice and BdG conventions as run_ns_kwant_ky.py, 2026-12-10):
  honeycomb, t = 1, a = 1 (= 0.246 nm), periodic in y via wraparound (k_y),
  armchair interface normal to x at X_I.
  Chemical potential mu(x) = mu_N + (mu_c - mu_N) g(x):
    x >= X_I : g = 1 (under the contact; pair potential Delta switched on)
    x <  X_I : g = exponential contact tail of length lam (shifted so g -> 0 at
               the left lead, no artificial step), or for lam = 0 a tanh step
               rounded over w = 3a (12-10: abrupt armchair steps scatter K<->K').
  mu_c = under-contact Fermi level from the src W-rule, held fixed (pinned by the
  metal); mu_N = gate-set level of the bare graphene (left lead).
  Delta is scaled up to 0.003 t (8.1 meV for t = 2.7 eV; xi = hbar v/Delta = 289a
  = 71 nm) so that |mu_c| <= 0.18 t stays in the Dirac regime (12-10 note).

G_NS(E) = sum_ky [N_e - R_ee + R_he],  G_N = same with Delta = 0 (BTK normalisation
by the junction's own normal-state conductance).

ONE validation: lam = 0, E -> 0 (E = 0.01-0.02 Delta), mu_c = 50 mu_N: k_y-integrated
G_NS/G_N0 = 4/3 with G_N0 = sum_ky N_e (ballistic N-side conductance), from
R_A(alpha) = cos^2(alpha) at eps = 0, U0 -> inf (Beenakker 2006, PRL 97 067007,
cond-mat/0604594): (int 2cos^3)/(int cos) = 4/3.

Outputs (next to this file): ns_lambda_validation.csv, ns_lambda_sweep.csv,
ns_lambda_dip.csv, ns_lambda_sweep.png
"""
import csv, os, sys, time
import numpy as np
import warnings
warnings.filterwarnings("ignore", message="MUMPS")
import kwant
import kwant.wraparound
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import hbar, e

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import graphene_contact_doping_model as cdm  # noqa: E402  (src, unchanged)
from graphene_fet_model import v_F  # noqa: E402

T_EV = 2.7          # eV, nearest-neighbour hopping
A_NM = 0.246        # nm, graphene lattice constant
VF = np.sqrt(3) / 2  # hbar v_F in t*a
DELTA = 0.003       # t
tau_x = np.array([[0, 1], [1, 0]])
tau_z = np.array([[1, 0], [0, -1]])
lat = kwant.lattice.honeycomb(a=1.0, norbs=2)
VY = lat.vec((-1, 2))
VX = lat.vec((1, 0))

# Superconductors: work function input (eV) and source.  Only Al is inside the
# src model's physisorbed class; Nb (chemisorbed/untabulated) and NbSe2 (vdW,
# larger d) are run with the same rule as stated inputs, flagged in RESULT.
SC = [
    ("Al", 4.22, 0.18e-3, "Khomyakov 2009 PRB 79 195425 Table I, calc. (111); Delta_Al ~0.18 meV"),
    ("Nb", 4.30, 1.5e-3, "Michaelson 1977 J. Appl. Phys. 48 4729 (polycrystalline); Delta_Nb ~1.5 meV"),
    ("NbSe2", 5.9, 1.2e-3, "value used by Takane 2017 arXiv:1706.03457; Delta ~1.2 meV"),
]
LAMS_NM = [0.0, 5.0, 15.0, 40.0]


def mu_contact_t(W):
    n = cdm.contact_edge_carrier_density(W)            # signed, n>0 electron-doped
    mu_eV = np.sign(n) * hbar * v_F * np.sqrt(np.pi * abs(n)) / e
    return mu_eV, mu_eV / T_EV


class P:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def make_g(lam, x_i):
    if lam <= 0:
        return lambda x: 0.5 * (1 + np.tanh((x - x_i) / 3.0))
    off = np.exp(-x_i / lam)
    return lambda x: 1.0 if x >= x_i else (np.exp((x - x_i) / lam) - off) / (1 - off)


def build(lam):
    x_i = 40.0 if lam <= 0 else float(np.ceil(7 * lam)) + 10
    L = x_i + 20
    g = make_g(lam, x_i)

    def onsite(site, p):
        x = site.pos[0]
        mu = p.mu_N + (p.mu_c - p.mu_N) * g(x)
        d = p.Delta if x >= x_i else 0.0
        return -mu * tau_z + d * tau_x

    def hop(s1, s2, p):
        return -1.0 * tau_z

    syst = kwant.Builder(kwant.TranslationalSymmetry(VY))
    syst[lat.shape(lambda pos: 0 <= pos[0] < L, (0, 0))] = onsite
    syst[lat.neighbors()] = hop
    ln = kwant.Builder(kwant.TranslationalSymmetry(-VX, VY))
    ln[lat.shape(lambda pos: True, (0, 0))] = lambda s, p: -p.mu_N * tau_z
    ln[lat.neighbors()] = hop
    ls = kwant.Builder(kwant.TranslationalSymmetry(VX, VY))
    ls[lat.shape(lambda pos: True, (0, 0))] = lambda s, p: -p.mu_c * tau_z + p.Delta * tau_x
    ls[lat.neighbors()] = hop
    fs = kwant.wraparound.wraparound(syst, coordinate_names="y")
    fs.attach_lead(kwant.wraparound.wraparound(ln, keep=0))
    fs.attach_lead(kwant.wraparound.wraparound(ls, keep=0))
    return fs.finalized()


def reflect(fsys, E, ky, p):
    s = kwant.smatrix(fsys, E, params=dict(p=p, k_y=ky * np.sqrt(3)))
    wf = s.lead_info[0].wave_functions
    nin = wf.shape[1] // 2
    if nin == 0:
        return 0, 0.0, 0.0
    we = np.sum(np.abs(wf[0::2, :]) ** 2, axis=0) / np.sum(np.abs(wf) ** 2, axis=0)
    e_in = np.where(we[:nin] > 0.5)[0]
    e_out = np.where(we[nin:] > 0.5)[0]
    h_out = np.where(we[nin:] < 0.5)[0]
    if len(e_in) == 0:
        return 0, 0.0, 0.0
    T = np.abs(s.submatrix(0, 0)) ** 2
    return len(e_in), T[np.ix_(e_out, e_in)].sum(), T[np.ix_(h_out, e_in)].sum()


def conductances(fsys, E, p, nky):
    """k_y-integrated (sum over a uniform grid, midpoint rule) N_e, G_NS, G_N."""
    ke = (p.mu_N + E) / VF
    kys = (np.arange(nky) + 0.5) / nky * 1.02 * ke  # k_y >= 0, symmetric
    Ne = Gns = Gn = 0.0
    pn = P(**{**p.__dict__, "Delta": 0.0})
    for ky in kys:
        ne, ree, rhe = reflect(fsys, E, ky, p)
        Ne += ne; Gns += ne - ree + rhe
        ne0, ree0, rhe0 = reflect(fsys, E, ky, pn)
        Gn += ne0 - ree0 + rhe0
    return Ne, Gns, Gn


def main():
    t0 = time.time()
    # ---------------- validation ----------------
    f0 = build(0.0)
    val = []
    for E in (0.01 * DELTA, 0.02 * DELTA):
        # mu_N = 2 Delta, mu_c = 50 mu_N; the step must stay rounded (w = 3a) on the
        # lattice, so mu_c is kept at 0.3t (S-side wavelength 18a >> w is not needed
        # for the limit; finite U0/mu_N = 50 shifts the continuum value by +0.8%).
        p = P(mu_N=0.006, mu_c=0.3, Delta=DELTA)
        Ne, Gns, Gn = conductances(f0, E, p, 200)
        val.append(dict(E_over_Delta=E / DELTA, mu_N_t=0.006, mu_c_t=0.3, Ne_sum=Ne,
                        G_NS_over_G_N0=Gns / Ne, G_N_over_G_N0=Gn / Ne, exact=4 / 3,
                        rel_err=(Gns / Ne) / (4 / 3) - 1))
        print("VALIDATION", val[-1], flush=True)
    worst = max(abs(v["rel_err"]) for v in val)
    status = "PASS" if worst < 0.02 else "FAIL"
    print(f"VALIDATION G_NS/G_N0 -> 4/3: max rel err {worst:.2e} -> {status}  ({time.time()-t0:.0f}s)", flush=True)
    with open(os.path.join(HERE, "ns_lambda_validation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)

    # ---------------- sweep ----------------
    mu_N = 0.5 * DELTA  # specular regime (E_F < Delta); Beenakker dip at eV = mu_N
    Es = np.array([0.1, 0.2, 0.3, 0.4, 0.45, 0.48, 0.52, 0.55, 0.6, 0.7, 0.8, 0.9]) * DELTA
    NKY = int(os.environ.get("NKY", "80"))
    rows, dips = [], []
    for name, W, dreal, src in SC:
        mu_eV, mu_c = mu_contact_t(W)
        for lam_nm in LAMS_NM:
            lam = lam_nm / A_NM
            fs = build(lam)
            p = P(mu_N=mu_N, mu_c=mu_c, Delta=DELTA)
            g = []
            for E in Es:
                Ne, Gns, Gn = conductances(fs, E, p, NKY)
                r = Gns / Gn if Gn > 1e-12 else np.nan
                g.append(r)
                rows.append(dict(SC=name, W_eV=W, mu_c_eV=mu_eV, mu_c_t=mu_c, lam_nm=lam_nm, lam_a=lam,
                                 mu_N_over_Delta=mu_N / DELTA, E_over_Delta=E / DELTA, Ne_sum=Ne,
                                 G_NS_over_G_N0=Gns / Ne, G_N_over_G_N0=Gn / Ne, G_NS_over_G_N=r))
            g = np.array(g)
            near = (Es > 0.44 * DELTA) & (Es < 0.56 * DELTA)
            vis = 1 - np.nanmin(g[near]) / np.nanmax(g)
            gn_mean = np.mean([rr["G_N_over_G_N0"] for rr in rows[-len(Es):]])
            dips.append(dict(SC=name, lam_nm=lam_nm, mu_c_eV=mu_eV, dip_visibility=vis,
                             G_min_near_muN=np.nanmin(g[near]), G_max=np.nanmax(g), mean_G_N_over_G_N0=gn_mean))
            print(f"{name:6s} lam={lam_nm:5.1f} nm mu_c={mu_eV:+.3f} eV  vis={vis:.3f}  G_N/G_N0={gn_mean:.3f}  ({time.time()-t0:.0f}s)", flush=True)
    with open(os.path.join(HERE, "ns_lambda_sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, "ns_lambda_dip.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dips[0])); w.writeheader(); w.writerows(dips)

    fig, ax = plt.subplots(1, 4, figsize=(15, 3.6))
    for i, (name, *_r) in enumerate(SC):
        for lam_nm in LAMS_NM:
            sel = [r for r in rows if r["SC"] == name and r["lam_nm"] == lam_nm]
            ax[i].plot([r["E_over_Delta"] for r in sel], [r["G_NS_over_G_N"] for r in sel], "o-", ms=3, label=f"λ = {lam_nm:g} nm")
        ax[i].axvline(mu_N / DELTA, ls=":", c="k")
        ax[i].set_title(f"{name}: μ_c = {sel[0]['mu_c_eV']:+.2f} eV, μ_N = 0.5Δ", fontsize=9)
        ax[i].set_xlabel("eV / Δ")
    ax[0].set_ylabel("G_NS / G_N"); ax[0].legend(fontsize=7)
    for name, *_r in SC:
        d = [x for x in dips if x["SC"] == name]
        ax[3].plot([x["lam_nm"] for x in d], [x["dip_visibility"] for x in d], "s-", label=name)
    ax[3].set_xlabel("λ (nm)"); ax[3].set_ylabel("dip visibility 1 − G(eV≈μ_N)/G_max"); ax[3].legend(fontsize=7)
    fig.suptitle("I5 exp 2: monolayer graphene/SC, src W-rule contact level, Δ = 0.003t (scaled), k_y-integrated", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "ns_lambda_sweep.png"), dpi=150)
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
