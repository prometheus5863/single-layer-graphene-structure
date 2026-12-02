"""I1, experiment 8 (2026-12-02): recalibrate the Au contact step on Malec's correct gate zero.

Background (I6 RESULT-2026-12-01, folded into I1): with Malec's channel CNP at +85 V (n_g = C_g (V_g - 85 V)/e),
the 11-23 calibration W - W0 = 0.59 eV (DV_AU = -0.59) puts the contact-edge neutrality n_c = 0 at V_g = +205 V,
not at the measured R_c maximum (+120 V). The 0.59 eV was fitted on the wrong (V_g = 0 neutral) mapping.

Today: one new number, DV*, chosen so that the contact edge is neutral at the measured peak:
    n_c(DV*, n_g*) = 0,   n_g* = C_g (120 V - 85 V)/e = 2.71e12 cm^-2
Everything else is the 12-01 model: R_c = R_mg(n_c) (TLM ladder) + junction term (ballistic R_J or src-style
diffusive R_extra), rho_c refitted per model, lambda (5/15/27 nm), L_c (0.5/1/10 um) to Passi 2018 at -40 V
(519 Ohm.um at n_g = -2e12 cm^-2), V0 = +85 V, shape only (normalised at -92.5 V), same digitised Malec Fig. 3B.

Checks (no refit beyond rho_c):
  (a) Malec shape: RMS log error, window peak position (data 120 V) and height (data 5.54, 2x rule)
  (b) Passi Dirac-point ratio R_c(CNP)/R_c(-40 V), measured 1372/519 = 2.64
  (c) I2: does DV* agree with the DFT work-function difference W_Au(111) - W0 = 5.54 - 5.40 = 0.14 eV
      (Giovannetti 2008 / Khomyakov 2009, the pair I2 validated), and is the ungated contact shift E_D - E_F
      inside the measured/DFT range (Khomyakov 0.19 eV, Giovannetti 0.26 eV, STS 0.25-0.55 eV)?

Validation (exactly ONE, new code path = the DV inversion): at n_c = 0, E_F(n_c) = 0, so the edge equation gives the
closed form DV* = -e n_g*/C_I. The numerical root of n_edge(DV, n_g*) = 0 must match it within the resolution set by
n_edge's own root tolerance (xtol = 1e6 m^-2 on n_c, i.e. |E_F(1e6 m^-2)| = 1.17e-6 eV, because E_F ~ sqrt(n) at n = 0).

Contact-neutral bins: the ballistic junction diverges at n_c = 0 exactly (zero Dirac transmission at the neutral edge),
while the channel CNP is puddle-regularised. The contact edge gets the same treatment: any gate bin with
|n_c| < n_puddle is replaced by the mean of R_c at the two gate densities where n_c = -n_puddle and +n_puddle.
src is imported (through I6 run_diffusive_head_to_head -> run_full_rc -> run_ballistic_junction) and not edited.
"""
import os, sys, csv, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
I6 = os.path.join(HERE, "..", "I6-ballistic-contact-junction")
sys.path.insert(0, I6)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.constants import e

with contextlib.redirect_stdout(io.StringIO()):
    import run_diffusive_head_to_head as hh       # re-runs I6 11-26..11-28 once; rewrites their outputs identically
bj = hh.bj
CG, n_puddle = hh.CG, hh.n_puddle
CI = bj.cdm.C_interface
V0, VPK = 85.0, 120.0

T = []; P = T.append
# ---- data (I6 11-30 digitisation of Malec & Davidovic 2011 Fig. 3B)
_L = [l for l in open(os.path.join(I6, "malec2011_fig3b_digitised.csv")) if not l.startswith("#")]
_H = _L[0].strip().split(",")
D = {h: np.array([float(l.strip().split(",")[i] or "nan") for l in _L[1:]]) for i, h in enumerate(_H)}
VG, R_d = D["Vg_V"], D["R_c_kOhm"]
d_norm = R_d / R_d[0]
ipk = int(np.argmax(R_d)); DPK = d_norm[ipk]

# ---- step 1: DV* and its validation
ng_star = CG * (VPK - V0) / e
dv_num = brentq(lambda dv: bj.n_edge(dv, ng_star), -2.0, 2.0, xtol=1e-12, rtol=1e-14)
dv_cf = -e * ng_star / CI
tol = abs(bj.EF(1e6)) * 2                      # resolution of n_edge's root (xtol = 1e6 m^-2), x2 margin
P(f"VALIDATION DV inversion: n_g* = C_g(120 - 85 V)/e = {ng_star*1e-4:.4e} cm^-2; numerical root DV* = {dv_num:.7f} eV "
  f"vs closed form -e n_g*/C_I = {dv_cf:.7f} eV (|diff| {abs(dv_num-dv_cf):.1e} eV, resolution of n_edge {tol:.1e} eV) -> "
  f"{'PASS' if abs(dv_num - dv_cf) < tol else 'FAIL'}")
DV_NEW = dv_cf
P(f"C_I = {CI:.4e} F/m^2 (src, d_I = 3.5 A). Old DV_AU = {bj.DV_AU:+.3f} eV -> new DV* = {DV_NEW:+.3f} eV "
  f"(ratio {DV_NEW/bj.DV_AU:.3f})")

# ---- (c) I2 comparison: implied W - W0 and the ungated contact shift
nc0_old = bj.n_edge(bj.DV_AU, 0.0); nc0_new = bj.n_edge(DV_NEW, 0.0)
ed_old, ed_new = -bj.EF(nc0_old), -bj.EF(nc0_new)          # E_D - E_F > 0 = p-type
P(""); P("I2 check: implied W - W0 (= -DV in this model) vs DFT, and ungated contact E_D - E_F vs published values")
P(f"  W - W0: Malec-fit old (V_g=0 neutral) {-bj.DV_AU:.2f} eV | Malec-fit new (CNP +85 V) {-DV_NEW:.3f} eV | "
  f"DFT Au(111) 5.54 - W0 5.40 = 0.14 eV (Giovannetti 2008 / Khomyakov 2009 Table I)")
P(f"  ungated n_c(n_g = 0): old {nc0_old*1e-4:+.3e} cm^-2 (E_D - E_F = {ed_old:+.3f} eV) | new {nc0_new*1e-4:+.3e} cm^-2 "
  f"(E_D - E_F = {ed_new:+.3f} eV)")
P(f"  published Au contact shift E_D - E_F: DFT Khomyakov 2009 +0.19, Giovannetti 2008 +0.26 eV; STS (Slawinska 2012) +0.25...+0.55 eV")
P(f"  new - DFT work-function difference: {(-DV_NEW) - 0.14:+.3f} eV ({(-DV_NEW)/0.14:.2f}x)")

# ---- rebuild the model on DV* (hh.rc / hh.junction read the module global DV_AU at call time)
def use_dv(dv):
    hh.DV_AU = dv; hh._cache.clear()

_ngpm = {}
def ng_contact_pm(dv):
    """gate densities where the contact edge sits at n_c = -n_puddle and +n_puddle"""
    if dv not in _ngpm:
        _ngpm[dv] = tuple(brentq(lambda g: bj.n_edge(dv, g) - s * n_puddle, -1e18, 1e18, xtol=1e8) for s in (-1, 1))
    return _ngpm[dv]

def rc_reg(model, ng, rho, lam, Lc):
    lo, hi = ng_contact_pm(hh.DV_AU)
    if lo < ng < hi:
        return np.mean([hh.rc(model, g, rho, lam, Lc) for g in (lo, hi)])
    return hh.rc(model, ng, rho, lam, Lc)

def model_curve(model, rho, lam, Lc, vgs, v0=V0):
    out = []
    for vg in vgs:
        ng = CG * (vg - v0) / e
        if vg == v0:
            out.append(np.mean([rc_reg(model, s * n_puddle, rho, lam, Lc) for s in (-1, 1)])); continue
        if abs(ng) < n_puddle: ng = np.sign(vg - v0) * n_puddle
        out.append(rc_reg(model, ng, rho, lam, Lc))
    return np.array(out)

def fit_rho(model, lam, Lc):
    f = lambda lr: hh.rc(model, -2e16, 10**lr, lam, Lc) - hh.PASSI_M40
    return 10**brentq(f, -16, -5, xtol=1e-7)

VX = np.arange(VG[-1] + 2.5, 250.01, 2.5)
use_dv(DV_NEW)
_lo, _hi = ng_contact_pm(DV_NEW)
P(""); P(f"Contact-neutral window |n_c| < n_puddle: n_g = {_lo*1e-4:+.3e} ... {_hi*1e-4:+.3e} cm^-2 = V_g {_lo*e/CG+V0:.1f} ... {_hi*e/CG+V0:.1f} V")
rows, curves, ext = [], {}, {}
P(""); P(f"DV* = {DV_NEW:+.3f} eV, V0 = 85 V. model | lambda | L_c | rho_c (Ohm.cm^2) | RMS log err | window peak V_g, ratio "
  f"(data {VG[ipk]:.0f} V, {DPK:.2f}) | R(0)/R(-92.5) (data {d_norm[VG==0][0]:.2f}) | Passi CNP/-40V (meas 2.64) | true peak to 250 V")
for model in ("ballistic", "diffusive"):
    for lam in hh.LAMS:
        for Lc in hh.LCS:
            try:
                rho = fit_rho(model, lam, Lc)
            except ValueError:
                P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | no rho_c fit"); continue
            m = model_curve(model, rho, lam, Lc, VG)
            mn = m / m[0]; nneg = int(np.sum(m <= 0))
            err = float(np.sqrt(np.mean(np.log(mn / d_norm)**2))) if nneg == 0 else float("inf")
            k = int(np.argmax(m))
            passi = hh.rc_cnp(model, rho, lam, Lc) / hh.PASSI_M40
            mx = model_curve(model, rho, lam, Lc, VX) / m[0]
            allv = np.concatenate([VG, VX]); alln = np.concatenate([mn, mx]); kk = int(np.argmax(alln))
            ok = (nneg == 0 and 0.5 <= mn[k] / DPK <= 2 and abs(VG[k] - VG[ipk]) <= 20)
            rows.append(dict(model=model, lam_nm=lam * 1e9, Lc_um=Lc * 1e6, DV_eV=DV_NEW, rho_c_Ohm_cm2=rho * 1e4,
                             rms_log_err=err, window_peak_Vg=VG[k], window_peak_ratio=mn[k], ratio_0V=mn[VG == 0][0],
                             passi_cnp_ratio=passi, model_peak_Vg=allv[kk], model_peak_ratio=alln[kk],
                             n_bins_Rc_le_0=nneg, peak_pass=int(ok)))
            curves[(model, lam, Lc)] = mn; ext[(model, lam, Lc)] = mx
            P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | {rho*1e4:.3e} | {err:.3f} | {VG[k]:6.1f}, {mn[k]:5.2f} | "
              f"{mn[VG==0][0]:5.2f} | {passi:5.2f} | {allv[kk]:6.1f}, {alln[kk]:6.2f}" + ("  PEAK PASS" if ok else "")
              + (f"  ** R_c <= 0 in {nneg} bins (V_g {VG[m <= 0].min():.0f}...{VG[m <= 0].max():.0f} V)" if nneg else ""))

P(""); P("Summary per model (over lambda, L_c): best RMS | peak within 2x and 20 V of 120 V | Passi CNP/-40 V range (2.64)")
for model in ("ballistic", "diffusive"):
    sel = [r for r in rows if r["model"] == model]
    fin = [r["rms_log_err"] for r in sel if np.isfinite(r["rms_log_err"])]
    best = min(sel, key=lambda r: r["rms_log_err"])
    P(f"  {model:9s}: best RMS {min(fin) if fin else float('inf'):.3f} (lambda {best['lam_nm']:.0f} nm, L_c {best['Lc_um']:g} um) | "
      f"peak pass {sum(r['peak_pass'] for r in sel)}/{len(sel)} | Passi {min(r['passi_cnp_ratio'] for r in sel):.2f}-"
      f"{max(r['passi_cnp_ratio'] for r in sel):.2f} | R_c <= 0 in {sum(1 for r in sel if r['n_bins_Rc_le_0'])}/{len(sel)} cases")
ref = list(csv.DictReader(open(os.path.join(I6, "malec_cnp85_results.csv"))))
P("  (12-01, DV = -0.59 eV, same V0: best RMS ballistic %.3f, diffusive %.3f; peak pass 0/9 and 0/9)" % (
    min(float(r["rms_log_err"]) for r in ref if r["model"] == "ballistic"),
    min(float(r["rms_log_err"]) for r in ref if r["model"] == "diffusive")))

with open(os.path.join(HERE, "malec_dv_recal_results.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
open(os.path.join(HERE, "malec_dv_recal_transcript.txt"), "w").write("\n".join(T) + "\n")
print("\n".join(T))

fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
allv = np.concatenate([VG, VX])
for ax, lam in zip(axs, hh.LAMS):
    ax.fill_between(VG, D["R_min_kOhm"] / R_d[0], D["R_max_kOhm"] / R_d[0], color="0.85", label="Malec 2011 Fig. 3B, 4 fields (spread)")
    ax.plot(VG, d_norm, "k.", ms=3, label="Malec 2011 Fig. 3B (digitised, median)")
    for j, model in enumerate(("ballistic", "diffusive")):
        for Lc, ls in zip(hh.LCS, (":", "-", "--")):
            if (model, lam, Lc) not in curves: continue
            c = np.concatenate([curves[(model, lam, Lc)], ext[(model, lam, Lc)]])
            ax.plot(allv, np.where(c > 0, c, np.nan), color=f"C{j}", ls=ls, lw=1.2, label=f"{model}, L_c = {Lc*1e6:g} µm")
    ax.axvline(V0, color="0.5", lw=0.7); ax.axvline(VPK, color="0.5", lw=0.7, ls="--"); ax.axvspan(VG[-1], allv[-1], color="0.95")
    ax.set_yscale("log"); ax.set_xlabel("V_g (V), Malec gate"); ax.set_title(f"λ = {lam*1e9:.0f} nm (shaded: beyond data)", fontsize=9)
axs[0].set_ylabel("R_c(V_g) / R_c(−92.5 V)"); axs[0].legend(fontsize=6)
fig.suptitle(f"I1 2026-12-02: Malec 2011 Fig. 3B vs model with DV* = {DV_NEW:+.3f} eV (contact neutral at 120 V), CNP at +85 V, ρ_c from Passi −40 V", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "malec_dv_recal.png"), dpi=150)
