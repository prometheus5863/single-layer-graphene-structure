"""I13 experiment 2 (2026-12-30): measured hole/electron I_c ratio of a BLG JJ (Kraft 2018 Fig. 3c), the first
both-polarity BLG dataset with known L found (Du 2015 thesis Ch. 4 has nnnn/npnn only: no pppp I_c values).

ONE validation: digitised I_c maximum vs the printed value (Kraft 2018 text: 1.86 uA at V_BG = 10 V); criterion |dev| <= 1 px
(0.043 dex, 10 %).

Output: the measured ratio I_c(V_CNP - dV)/I_c(V_CNP + dV) at |dV| = 1, 2, 4, 6, 8, 9.5 V by log-linear interpolation,
for V_CNP = -0.37 V (midpoint of the two near-CNP markers) and the bracket -0.9 / +0.16 V; plus the data-level contrast with
the monolayer ratios measured in I12 (Ben Shalom 2016 composite 0.215-0.240, Amet 2016 J3 0.17-0.18).
No model is run today.
"""
import csv, os
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
rows = [r for r in csv.DictReader(l for l in open(os.path.join(HERE, "kraft2018_fig3c_Ic_digitised.csv")) if not l.startswith("#"))]
V = np.array([float(r["V_BG_V"]) for r in rows]); I = np.array([float(r["Ic_uA"]) for r in rows])
o = np.argsort(V); V, I = V[o], I[o]
# validation
dev_dex = np.log10(I.max()) - np.log10(1.86)
print(f"VALIDATION digitised max {I.max():.3f} uA vs printed 1.86 uA: {dev_dex:+.4f} dex (crit 0.043) -> {'PASS' if abs(dev_dex) <= 0.043 else 'FAIL'}")
neg, pos = V < -0.5, V > 0.5   # branches, excluding the two near-CNP markers
def logI(v, m): return np.interp(v, V[m], np.log10(I[m]))
dVs = [1.0, 2.0, 4.0, 6.0, 8.0, 9.5]
out = []
for cnp in (-0.37, -0.90, 0.16):
    for dv in dVs:
        vh, ve = cnp - dv, cnp + dv
        if vh < V[neg].min() or ve > V[pos].max() or vh > V[neg].max() or ve < V[pos].min():
            r = float("nan")
        else:
            r = 10 ** (logI(vh, neg) - logI(ve, pos))
        out.append(dict(V_cnp=cnp, dV=dv, n_1e12=0.4 * dv, ratio=r))
        print(f"V_CNP {cnp:+.2f}  |dV| {dv:4.1f} V (|n| ~ {0.4*dv:.1f}e12): I_c(h)/I_c(e) = {r:.4f}")
with open(os.path.join(HERE, "kraft_ic_pn_ratio.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
c = [d["ratio"] for d in out if d["V_cnp"] == -0.37]
print(f"BLG measured ratio range (V_CNP -0.37): {np.nanmin(c):.3f}-{np.nanmax(c):.3f}; ML measured (I12): 0.17-0.24 -> BLG/ML {np.nanmin(c)/0.24:.2f}-{np.nanmax(c)/0.17:.2f}")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].semilogy(V, I, "r+-"); ax[0].set_xlabel("V_BG (V)"); ax[0].set_ylabel("I_c (uA)"); ax[0].set_title("Kraft 2018 Fig. 3c (digitised)")
for cnp, s in ((-0.37, "o-"), (-0.9, "v--"), (0.16, "^--")):
    d = [x for x in out if x["V_cnp"] == cnp]
    ax[1].plot([x["n_1e12"] for x in d], [x["ratio"] for x in d], s, label=f"BLG Kraft, V_CNP {cnp:+.2f} V")
ax[1].axhspan(0.17, 0.24, color="0.85", label="ML measured (Ben Shalom, Amet; I12)")
ax[1].set_xlabel("|n| (1e12 cm^-2, 0.4e12/V)"); ax[1].set_ylabel("I_c(hole)/I_c(electron)"); ax[1].set_ylim(0, 0.3); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "kraft_ic_pn_ratio.png"), dpi=150)
