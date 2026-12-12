"""I5 experiment 3 (2026-12-12): close kill clause 2 at long contact tails.

Kill clause 2 (FORGE.md / IDEAS.md): "the profile changes dip visibility < 10 %
for lambda = 5-250 nm".  Experiment 2 (12-11) covered 0-40 nm (change <= 1.7 %).
This run adds lambda = 100 and 250 nm at the dip energies only, NbSe2 first (the
only SC with a lambda trend), then Al (Nb is indistinguishable from Al, 12-11).

Builder, contact level (src W-rule, imported unchanged via run_ns_lambda_sweep),
Delta = 0.003 t, mu_N = 0.5 Delta and the k_y grid (NKY = 80) are exactly those of
run_ns_lambda_sweep.py.  Energies are reduced to E/Delta = 0.1, 0.45, 0.48, 0.52,
0.55, 0.9.  So that today's visibilities are comparable with 12-11, the reference
visibilities at lambda = 0 and 40 nm are recomputed from the committed
ns_lambda_sweep.csv on the SAME energy subset (no re-run).

ONE validation (exact limit): the longest system (lambda = 250 nm geometry) with
Delta = 0 and mu_c = mu_N is a uniform clean sheet, so every open channel must be
fully transmitted: G_N / G_N0 = 1 exactly (checked at E = 0.5 Delta).

Usage: python run_ns_long_lambda.py NbSe2|Al   (one SC per process; then
       python run_ns_long_lambda.py combine)
"""
import csv, os, sys, time
import numpy as np
import warnings
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_ns_lambda_sweep as ex2  # noqa: E402  (12-11 builder; imports src unchanged)

DELTA = ex2.DELTA
MU_N = 0.5 * DELTA
E_SET = [0.1, 0.45, 0.48, 0.52, 0.55, 0.9]
LAMS_NM = [100.0, 250.0]
NKY = 80
W_OF = {name: W for name, W, *_ in ex2.SC}


def vis_of(es, gs):
    es, gs = np.asarray(es), np.asarray(gs)
    near = (es > 0.44) & (es < 0.56)
    return 1 - np.nanmin(gs[near]) / np.nanmax(gs), np.nanmin(gs[near]), np.nanmax(gs)


def validate():
    lam = LAMS_NM[-1] / ex2.A_NM
    fs = ex2.build(lam)
    p = ex2.P(mu_N=MU_N, mu_c=MU_N, Delta=0.0)
    Ne, Gns, Gn = ex2.conductances(fs, 0.5 * DELTA, p, 40)
    r = Gn / Ne
    st = "PASS" if abs(r - 1) < 1e-3 else "FAIL"
    print(f"VALIDATION uniform sheet (lambda=250 nm geometry, Delta=0): G_N/G_N0 = {r:.6f} (exact 1) -> {st}", flush=True)
    with open(os.path.join(HERE, "ns_long_lambda_validation.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["geometry_lam_nm", "E_over_Delta", "Ne_sum", "G_N_over_G_N0", "exact", "abs_err", "status"])
        w.writerow([LAMS_NM[-1], 0.5, Ne, r, 1.0, abs(r - 1), st])


def run(name):
    t0 = time.time()
    mu_eV, mu_c = ex2.mu_contact_t(W_OF[name])
    rows = []
    for lam_nm in LAMS_NM:
        fs = ex2.build(lam_nm / ex2.A_NM)
        p = ex2.P(mu_N=MU_N, mu_c=mu_c, Delta=DELTA)
        for eo in E_SET:
            Ne, Gns, Gn = ex2.conductances(fs, eo * DELTA, p, NKY)
            rows.append(dict(SC=name, mu_c_eV=mu_eV, lam_nm=lam_nm, E_over_Delta=eo, Ne_sum=Ne,
                             G_NS_over_G_N0=Gns / Ne, G_N_over_G_N0=Gn / Ne,
                             G_NS_over_G_N=Gns / Gn if Gn > 1e-12 else np.nan))
            print(f"{name} lam={lam_nm:g} E={eo} G_NS/G_N={rows[-1]['G_NS_over_G_N']:.4f} "
                  f"G_N/G_N0={rows[-1]['G_N_over_G_N0']:.4f} ({time.time()-t0:.0f}s)", flush=True)
    with open(os.path.join(HERE, f"ns_long_lambda_{name}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def combine():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = list(csv.DictReader(open(os.path.join(HERE, "ns_lambda_sweep.csv"))))
    out = []
    for name in ("NbSe2", "Al"):
        pts = {}
        for r in ref:
            eo = round(float(r["E_over_Delta"]), 4)
            if r["SC"] == name and eo in E_SET:
                pts.setdefault(float(r["lam_nm"]), []).append((eo, float(r["G_NS_over_G_N"]), float(r["G_N_over_G_N0"])))
        for r in csv.DictReader(open(os.path.join(HERE, f"ns_long_lambda_{name}.csv"))):
            pts.setdefault(float(r["lam_nm"]), []).append((float(r["E_over_Delta"]), float(r["G_NS_over_G_N"]), float(r["G_N_over_G_N0"])))
        v0 = None
        for lam in sorted(pts):
            d = sorted(pts[lam])
            v, gmin, gmax = vis_of([x[0] for x in d], [x[1] for x in d])
            v0 = v if lam == 0 else v0
            out.append(dict(SC=name, lam_nm=lam, source="12-11 csv (subset)" if lam <= 40 else "12-12 run",
                            dip_visibility=v, rel_change_vs_lam0=v / v0 - 1, G_min_near_muN=gmin, G_max=gmax,
                            G_NS_over_G_N_at_0p9=[x[1] for x in d if x[0] == 0.9][0],
                            mean_G_N_over_G_N0=np.mean([x[2] for x in d])))
    with open(os.path.join(HERE, "ns_long_lambda_dip.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    for o in out:
        print(f"{o['SC']:6s} lam={o['lam_nm']:5.0f} vis={o['dip_visibility']:.4f} "
              f"change={100*o['rel_change_vs_lam0']:+.2f}% G(0.9)={o['G_NS_over_G_N_at_0p9']:.3f} G_N/G_N0={o['mean_G_N_over_G_N0']:.3f}")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for name, m in (("NbSe2", "s-"), ("Al", "o-")):
        d = [o for o in out if o["SC"] == name]
        ax[0].plot([max(o["lam_nm"], 1) for o in d], [100 * o["rel_change_vs_lam0"] for o in d], m, label=name)
        ax[1].plot([max(o["lam_nm"], 1) for o in d], [o["mean_G_N_over_G_N0"] for o in d], m, label=name)
    for a in ax:
        a.set_xscale("log"); a.set_xlabel("λ (nm)  (λ = 0 plotted at 1 nm)"); a.legend(fontsize=8)
    ax[0].axhspan(-10, 10, color="0.9", label="kill band ±10 %")
    ax[0].set_ylabel("dip visibility change vs λ = 0 (%)")
    ax[1].set_ylabel("G_N / G_N0 (mean over E set)")
    fig.suptitle("I5 exp 3: kill clause 2 over λ = 0–250 nm (μ_N = 0.5Δ, Δ = 0.003t, k_y-integrated)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "ns_long_lambda.png"), dpi=150)


if __name__ == "__main__":
    arg = sys.argv[1]
    if arg == "validate":
        validate()
    elif arg == "combine":
        combine()
    else:
        run(arg)
