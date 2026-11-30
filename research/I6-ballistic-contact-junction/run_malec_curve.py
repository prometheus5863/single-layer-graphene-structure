"""I6, experiment 4 (2026-11-30): tie-breaker on the full Malec 2011 Fig. 3B R_c(V_g) curve, ballistic vs diffusive.

11-28 compared the two junction models on two single ratios and split (Passi favoured ballistic, Malec 0/-100 V
favoured diffusive). Today the whole Malec curve (digitised from Fig. 3B into malec2011_fig3b_digitised.csv,
-92.5...+135 V, peak near +120 V) is used instead of one ratio.

Procedure (no new physics, same model as 11-28):
  R_c(V_g) = R_mg(n_c) + junction term, junction = ballistic R_J or src-style diffusive R_extra,
  rho_c fixed per model, lambda and L_c to Passi 2018 at -40 V (519 Ohm.um) at n_g = -2e12 cm^-2 (as 11-28),
  channel density on Malec's gate n_g = C_g V_g / e with C_g = 12.4 nF/cm^2 and V_g = 0 neutral (11-27 mapping, the
  one I1's W - W0 = 0.59 eV was calibrated on); |n_g| < n_puddle is clipped to +/- n_puddle and V_g = 0 averages both.
Because Malec's grains are a different interface from Passi's, only the SHAPE is compared:
  model and data are both normalised to their value at V_g = -92.5 V (the first digitised bin).
Metrics: RMS of log(model/data) over all digitised bins; peak position; R_c(peak)/R_c(-92.5 V) (data ~5.3).

Validation (exactly ONE, new code path = the digitisation): digitised R_c(0 V) against the paper's text value
915 Ohm (same grain). src is imported (through run_full_rc / run_diffusive_head_to_head) and not edited.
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

T = []; P = T.append
# ---- data
_L = [l for l in open(os.path.join(HERE, "malec2011_fig3b_digitised.csv")) if not l.startswith("#")]
_H = _L[0].strip().split(",")
D = {h: np.array([float(l.strip().split(",")[i] or "nan") for l in _L[1:]]) for i, h in enumerate(_H)}
vg_d, R_d = D["Vg_V"], D["R_c_kOhm"]
r0 = R_d[vg_d == 0][0] * 1e3
P(f"VALIDATION digitisation: R_c(0 V) = {r0:.0f} Ohm vs text 915 Ohm (rel. err {abs(r0/915-1):.1e}) -> "
  f"{'PASS' if abs(r0/915-1) < 0.05 else 'FAIL'}   [cross-check, not counted: R_c(-92.5 V) = {R_d[0]*140:.1f} Ohm.um vs text 95 at -100 V]")
d_norm = R_d / R_d[0]
ipk = np.argmax(R_d)
P(f"Data: peak R_c = {R_d[ipk]:.2f} kOhm at V_g = {vg_d[ipk]:.1f} V; peak / R_c(-92.5 V) = {d_norm[ipk]:.2f}; "
  f"R_c(0)/R_c(-92.5) = {d_norm[vg_d == 0][0]:.2f}; colour spread at peak {D['R_min_kOhm'][ipk]:.2f}-{D['R_max_kOhm'][ipk]:.2f} kOhm")

def model_curve(model, rho, lam, Lc, vgs):
    out = []
    for vg in vgs:
        ng = CG * vg / e
        if vg == 0:
            out.append(np.mean([rc(model, s * n_puddle, rho, lam, Lc) for s in (-1, 1)])); continue
        if abs(ng) < n_puddle: ng = np.sign(vg) * n_puddle
        out.append(rc(model, ng, rho, lam, Lc))
    return np.array(out)

VG = vg_d.copy()
rows, curves = [], {}
P(""); P("model | lambda | L_c | rho_c (Ohm.cm^2) | RMS log err (shape) | peak V_g | peak/R(-92.5) (data %.2f) | R(0)/R(-92.5) (data %.2f)"
  % (d_norm[ipk], d_norm[vg_d == 0][0]))
for model in ("ballistic", "diffusive"):
    for lam in hh.LAMS:
        for Lc in hh.LCS:
            f = lambda lr: rc(model, -2e16, 10**lr, lam, Lc) - hh.PASSI_M40
            try:
                rho = 10**brentq(f, -16, -5, xtol=1e-7)
            except ValueError:
                P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | no fit"); continue
            m = model_curve(model, rho, lam, Lc, VG)
            mn = m / m[0]
            nneg = int(np.sum(m <= 0))      # diffusive R_extra < 0 can outweigh R_mg: total R_c <= 0 is unphysical
            err = float(np.sqrt(np.mean(np.log(mn / d_norm)**2))) if nneg == 0 else float("inf")
            k = int(np.argmax(m))
            rows.append(dict(model=model, lam_nm=lam * 1e9, Lc_um=Lc * 1e6, rho_c_Ohm_cm2=rho * 1e4, rms_log_err=err,
                             peak_Vg=VG[k], peak_ratio=mn[k], ratio_0V=mn[VG == 0][0], n_bins_Rc_le_0=nneg))
            curves[(model, lam, Lc)] = mn
            P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | {rho*1e4:.3e} | {err:.3f} | {VG[k]:6.1f} | {mn[k]:5.2f} | {mn[VG == 0][0]:5.2f}"
              + (f"  ** R_c <= 0 in {nneg} bins (V_g {VG[m <= 0].min():.0f}...{VG[m <= 0].max():.0f} V): unphysical, err = inf" if nneg else ""))

P(""); P("Verdict per lambda (best and worst over L_c):")
for lam in hh.LAMS:
    eb = [r["rms_log_err"] for r in rows if r["model"] == "ballistic" and r["lam_nm"] == lam * 1e9]
    ed = [r["rms_log_err"] for r in rows if r["model"] == "diffusive" and r["lam_nm"] == lam * 1e9]
    P(f"  lambda = {lam*1e9:2.0f} nm: ballistic {min(eb):.3f}-{max(eb):.3f} | diffusive {min(ed):.3f}-{max(ed):.3f} -> "
      f"{'BALLISTIC' if max(eb) < min(ed) else 'DIFFUSIVE' if max(ed) < min(eb) else 'OVERLAP'} closer")
# branch-resolved errors at L_c = 1 um (p-side up to the bulk max 85 V, and the contact-peak region 85-135 V)
P(""); P("Branch-resolved RMS log error at L_c = 1 um: V_g <= 85 V | V_g > 85 V")
for model in ("ballistic", "diffusive"):
    for lam in hh.LAMS:
        mn = curves[(model, lam, 1e-6)]; lo = VG <= 85
        if np.any(mn <= 0): P(f"  {model:9s} lambda = {lam*1e9:2.0f} nm: R_c <= 0 in some bins (see above)"); continue
        e1 = np.sqrt(np.mean(np.log(mn[lo] / d_norm[lo])**2)); e2 = np.sqrt(np.mean(np.log(mn[~lo] / d_norm[~lo])**2))
        P(f"  {model:9s} lambda = {lam*1e9:2.0f} nm: {e1:.3f} | {e2:.3f}")

with open(os.path.join(HERE, "malec_curve_results.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
open(os.path.join(HERE, "malec_curve_transcript.txt"), "w").write("\n".join(T) + "\n")
print("\n".join(T))

fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, lam in zip(axs, hh.LAMS):
    ax.fill_between(VG, D["R_min_kOhm"] / R_d[0], D["R_max_kOhm"] / R_d[0], color="0.85", label="Malec Fig. 3B, 4 fields (spread)")
    ax.plot(VG, d_norm, "k.", ms=3, label="Malec Fig. 3B (digitised, median)")
    for j, model in enumerate(("ballistic", "diffusive")):
        for Lc, ls in zip(hh.LCS, (":", "-", "--")):
            c = curves[(model, lam, Lc)]
            ax.plot(VG, np.where(c > 0, c, np.nan), color=f"C{j}", ls=ls, lw=1.2,
                    label=f"{model}, L_c = {Lc*1e6:g} µm")
    ax.set_yscale("log"); ax.set_xlabel("V_g (V), Malec gate"); ax.set_title(f"λ = {lam*1e9:.0f} nm (gaps: model R_c ≤ 0)", fontsize=9)
axs[0].set_ylabel("R_c(V_g) / R_c(−92.5 V)"); axs[0].legend(fontsize=6)
fig.suptitle("I6 2026-11-30: full Malec 2011 Fig. 3B R_c(V_g) vs one-parameter model (ρ_c from Passi −40 V), shape only", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "malec_curve.png"), dpi=150)
