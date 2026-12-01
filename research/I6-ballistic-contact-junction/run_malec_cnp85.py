"""I6, experiment 5 (2026-12-01): the Malec 2011 Fig. 3B curve again, with the gap channel's CNP at +85 V.

11-30 (run_malec_curve.py) mapped Malec's gate as n_g = C_g V_g / e (V_g = 0 neutral). Both models then showed a ~2x
step at 0 V that the data do not have. Malec's own Fig. 2C puts the bulk (gap-channel) resistance maximum at +85 V,
so today the only change is the mapping
    n_g = C_g (V_g - V0) / e,   V0 = +85 V,   C_g = 12.4 nF/cm^2
with everything else as on 11-30: same R_c = R_mg(n_c) + junction (ballistic R_J or src-style diffusive R_extra),
the contact calibration W - W0 (DV_AU = -0.59 eV) unchanged, rho_c refitted per model, lambda, L_c to Passi -40 V
(519 Ohm.um at n_g = -2e12 cm^-2), |n_g| < n_puddle clipped, the CNP bin itself averaging both sides.
Shape only: model and data both normalised at V_g = -92.5 V.

Questions (from RESULT-2026-11-30): (1) does the step move off 0 V; (2) where does the model contact peak go (the
sweep is extended to +400 V beyond the data, for locating the peak only); (3) does either model get the peak height
within 2x of the data's 5.54 (decision rule: if neither does, write up the split and fold I6 into I1).

Validation (exactly ONE, new code path = the shifted mapping): with V0 = 0 the code must reproduce the 11-30
malec_curve_results.csv (rms_log_err, peak_Vg, peak_ratio, ratio_0V for all 18 rows) to the 6 printed digits.
src is imported (through run_diffusive_head_to_head -> run_full_rc -> run_ballistic_junction) and not edited.
"""
import os, sys, csv, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.constants import e

with contextlib.redirect_stdout(io.StringIO()):
    import run_diffusive_head_to_head as hh       # re-runs 11-28 once; rewrites its outputs identically
rc, n_puddle, CG = hh.rc, hh.n_puddle, hh.CG
V0 = 85.0

T = []; P = T.append
_L = [l for l in open(os.path.join(HERE, "malec2011_fig3b_digitised.csv")) if not l.startswith("#")]
_H = _L[0].strip().split(",")
D = {h: np.array([float(l.strip().split(",")[i] or "nan") for l in _L[1:]]) for i, h in enumerate(_H)}
VG, R_d = D["Vg_V"], D["R_c_kOhm"]
d_norm = R_d / R_d[0]
ipk = int(np.argmax(R_d))
DPK = d_norm[ipk]

def model_curve(model, rho, lam, Lc, vgs, v0):
    out = []
    for vg in vgs:
        ng = CG * (vg - v0) / e
        if vg == v0:
            out.append(np.mean([rc(model, s * n_puddle, rho, lam, Lc) for s in (-1, 1)])); continue
        if abs(ng) < n_puddle: ng = np.sign(vg - v0) * n_puddle
        out.append(rc(model, ng, rho, lam, Lc))
    return np.array(out)

def fit_rho(model, lam, Lc):
    f = lambda lr: rc(model, -2e16, 10**lr, lam, Lc) - hh.PASSI_M40
    return 10**brentq(f, -16, -5, xtol=1e-7)

def metrics(m):
    mn = m / m[0]
    nneg = int(np.sum(m <= 0))
    err = float(np.sqrt(np.mean(np.log(mn / d_norm)**2))) if nneg == 0 else float("inf")
    k = int(np.argmax(m))
    return mn, err, VG[k], mn[k], mn[VG == 0][0], nneg

RHO = {(mo, la, lc): fit_rho(mo, la, lc) for mo in ("ballistic", "diffusive") for la in hh.LAMS for lc in hh.LCS}

# ---- validation: V0 = 0 reproduces 11-30
old = list(csv.DictReader(open(os.path.join(HERE, "malec_curve_results.csv"))))
worst = 0.0
for r in old:
    key = (r["model"], float(r["lam_nm"]) * 1e-9, float(r["Lc_um"]) * 1e-6)
    key = next(k for k in RHO if k[0] == key[0] and abs(k[1] - key[1]) < 1e-12 and abs(k[2] - key[2]) < 1e-12)
    _, err, pv, pr, r0, _ = metrics(model_curve(*key[:1], RHO[key], key[1], key[2], VG, 0.0))
    for new, ref in ((err, r["rms_log_err"]), (pv, r["peak_Vg"]), (pr, r["peak_ratio"]), (r0, r["ratio_0V"])):
        ref = float(ref)
        if np.isinf(ref) and np.isinf(new): continue
        worst = max(worst, abs(new / ref - 1) if ref else abs(new))
P(f"VALIDATION V0 = 0 limit: {len(old)} rows of 11-30 malec_curve_results.csv reproduced, worst rel. dev. {worst:.1e} "
  f"(6-digit CSV) -> {'PASS' if worst < 5e-6 else 'FAIL'}")
P(f"Data: peak / R(-92.5 V) = {DPK:.2f} at {VG[ipk]:.1f} V; R(0)/R(-92.5) = {d_norm[VG == 0][0]:.2f}; mapping today n_g = C_g (V_g - {V0:.0f} V)/e, "
  f"so the window -92.5...+135 V is n_g = {CG*(VG[0]-V0)/e*1e-4:+.2e} ... {CG*(VG[-1]-V0)/e*1e-4:+.2e} cm^-2")

# where the contact edge itself crosses neutrality (model contact peak), in Malec gate volts under each mapping
ng_star = brentq(lambda g: hh.n_edge(hh.DV_AU, g), -1e18, 1e18, xtol=1e8)
P(f"Contact edge n_c = 0 at n_g = {ng_star*1e-4:+.3e} cm^-2 -> V_g = {ng_star*e/CG:.1f} V (V0 = 0) or {ng_star*e/CG + V0:.1f} V (V0 = 85)")

VX = np.arange(VG[-1] + 2.5, 400.01, 2.5)        # beyond the data: only to locate the model peak
rows, curves, ext = [], {}, {}
P(""); P(f"model | lambda | L_c | RMS log err (shape) | max in window: V_g, ratio (data {DPK:.2f}) | R(0)/R(-92.5) (data {d_norm[VG==0][0]:.2f}) "
  f"| step across V0: R(V0+2.5)/R(V0-2.5) | true model peak (to 400 V): V_g, ratio")
for model in ("ballistic", "diffusive"):
    for lam in hh.LAMS:
        for Lc in hh.LCS:
            rho = RHO[(model, lam, Lc)]
            m = model_curve(model, rho, lam, Lc, VG, V0)
            mn, err, pv, pr, r0, nneg = metrics(m)
            i_lo, i_hi = np.where(VG == V0 - 2.5)[0][0], np.where(VG == V0 + 2.5)[0][0]
            step = m[i_hi] / m[i_lo]
            mx = model_curve(model, rho, lam, Lc, VX, V0) / m[0]
            allv = np.concatenate([VG, VX]); alln = np.concatenate([mn, mx]); kk = int(np.argmax(alln))
            rows.append(dict(model=model, lam_nm=lam * 1e9, Lc_um=Lc * 1e6, rho_c_Ohm_cm2=rho * 1e4, rms_log_err=err,
                             window_peak_Vg=pv, window_peak_ratio=pr, ratio_0V=r0, step_at_V0=step,
                             model_peak_Vg=allv[kk], model_peak_ratio=alln[kk], n_bins_Rc_le_0=nneg))
            curves[(model, lam, Lc)] = mn; ext[(model, lam, Lc)] = mx
            P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | {err:.3f} | {pv:6.1f}, {pr:5.2f} | {r0:5.2f} | {step:5.2f} | {allv[kk]:6.1f}, {alln[kk]:6.2f}"
              + (f"  ** R_c <= 0 in {nneg} bins (V_g {VG[m <= 0].min():.0f}...{VG[m <= 0].max():.0f} V)" if nneg else ""))

P(""); P("Verdict per lambda (best-worst over L_c): shape error | within-window peak ratio (2x rule: 2.77-11.08)")
for lam in hh.LAMS:
    s = []
    for model in ("ballistic", "diffusive"):
        sel = [r for r in rows if r["model"] == model and r["lam_nm"] == lam * 1e9]
        e_ = [r["rms_log_err"] for r in sel]; p_ = [r["window_peak_ratio"] for r in sel]
        ok = sum(1 for r in sel if 0.5 <= r["window_peak_ratio"] / DPK <= 2 and r["n_bins_Rc_le_0"] == 0)
        s.append(f"{model} {min(e_):.3f}-{max(e_):.3f} | {min(p_):.2f}-{max(p_):.2f} ({ok}/3 within 2x)")
    P(f"  lambda = {lam*1e9:2.0f} nm: " + " || ".join(s))
n_ok = {mo: sum(1 for r in rows if r["model"] == mo and 0.5 <= r["window_peak_ratio"] / DPK <= 2 and r["n_bins_Rc_le_0"] == 0
                and abs(r["window_peak_Vg"] - VG[ipk]) <= 20) for mo in ("ballistic", "diffusive")}
P(f"Peak height within 2x AND window peak within 20 V of {VG[ipk]:.0f} V: ballistic {n_ok['ballistic']}/9, diffusive {n_ok['diffusive']}/9")

with open(os.path.join(HERE, "malec_cnp85_results.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
open(os.path.join(HERE, "malec_cnp85_transcript.txt"), "w").write("\n".join(T) + "\n")
print("\n".join(T))

fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
allv = np.concatenate([VG, VX])
for ax, lam in zip(axs, hh.LAMS):
    ax.fill_between(VG, D["R_min_kOhm"] / R_d[0], D["R_max_kOhm"] / R_d[0], color="0.85", label="Malec Fig. 3B, 4 fields (spread)")
    ax.plot(VG, d_norm, "k.", ms=3, label="Malec Fig. 3B (digitised, median)")
    for j, model in enumerate(("ballistic", "diffusive")):
        for Lc, ls in zip(hh.LCS, (":", "-", "--")):
            c = np.concatenate([curves[(model, lam, Lc)], ext[(model, lam, Lc)]])
            ax.plot(allv, np.where(c > 0, c, np.nan), color=f"C{j}", ls=ls, lw=1.2, label=f"{model}, L_c = {Lc*1e6:g} µm")
    ax.axvline(V0, color="0.5", lw=0.7); ax.axvspan(VG[-1], allv[-1], color="0.95")
    ax.set_yscale("log"); ax.set_xlabel("V_g (V), Malec gate"); ax.set_title(f"λ = {lam*1e9:.0f} nm (shaded: beyond data)", fontsize=9)
axs[0].set_ylabel("R_c(V_g) / R_c(−92.5 V)"); axs[0].legend(fontsize=6)
fig.suptitle("I6 2026-12-01: Malec 2011 Fig. 3B vs one-parameter model with the gap-channel CNP at +85 V (W − W0 unchanged), shape only", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "malec_cnp85.png"), dpi=150)
