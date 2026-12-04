"""I1, experiment 9 (2026-12-04): Gaussian puddle average of the contact edge, so the contact peak position is testable.

Background (RESULT-2026-12-02): with DV* = -0.172 eV (contact neutral at Malec's measured R_c peak, 120 V; CNP at +85 V)
the Malec shape RMS fell to 0.145 (ballistic) / 0.152 (diffusive), but the ballistic junction diverges at n_c = 0 and
the 12-02 fix (replace every bin with |n_c| < n_puddle by the mean of the two window edges) makes the curve flat over
V_g = 97-143 V, so the peak position could not be tested.

Today: the flat window is replaced by a Gaussian distribution of the contact-edge density,
    n_c = n_c0(n_g) + delta,   delta ~ N(0, sigma_n),   sigma_n = n_puddle (src, 5e11 cm^-2),
with the channel density n_g held fixed (channel CNP clipping as on 12-02). Puddles (tens of nm) are much smaller than
the contact width, so strips of the contact edge with different local n_c conduct in PARALLEL: the primary rule
averages the conductance,  1/R_c = < 1/R_c(n_c0 + delta) >.  The series rule  R_c = < R_c(n_c0 + delta) >  is
reported as the opposite bracket. Everything else is the 12-02 model (R_c = R_mg TLM ladder + ballistic R_J or
src-style diffusive R_extra; rho_c refitted per model, lambda 5/15/27 nm, L_c 0.5/1/10 um to Passi -40 V; same
digitised Malec Fig. 3B; shape normalised at -92.5 V). No parameter is tuned to today's comparison.

Quadrature: R_c(n_c) has an inverse-square-root singularity (ballistic) / sqrt kink at n_c = 0, so Gauss-Hermite is
inaccurate. The Gaussian is truncated at +/-5 sigma (renormalised) and, when the neutral point delta0 = -n_c0 lies
inside, split there with delta = delta0 -/+ t^2 on each side (Gauss-Legendre in t), which removes the singularity.

Validation (exactly ONE, new code path = this quadrature): at n_c0 = 0 the Gaussian mean of sqrt|n| (the Sharvin
conductance shape, i.e. the same singular point) is exactly sigma^(1/2) 2^(1/4) Gamma(3/4) / sqrt(pi).
The averaged mean of 1/sqrt|n| (the series-rule singularity) is sigma^(-1/2) 2^(-1/4) Gamma(1/4) / sqrt(pi).
src is imported through the I6 scripts and not edited.
"""
import os, sys, csv, io, contextlib, multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
I6 = os.path.join(HERE, "..", "I6-ballistic-contact-junction")
sys.path.insert(0, I6)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.special import gamma
from scipy.constants import e

with contextlib.redirect_stdout(io.StringIO()):
    import run_diffusive_head_to_head as hh       # re-runs I6 11-26..11-28 once; rewrites their outputs identically
bj = hh.bj
CG, n_puddle = hh.CG, hh.n_puddle
CI = bj.cdm.C_interface
V0, VPK = 85.0, 120.0
DV = -e * CG * (VPK - V0) / e / CI                # DV* from 12-02 (closed form, validated there)
SIG = n_puddle
KTRUNC, MQ = 5.0, 12

T = []; P = T.append

# ---- Gaussian quadrature with the neutral point removed
_gl_t, _gl_w = np.polynomial.legendre.leggauss(MQ)
def gauss_nodes(nc0, sig=SIG):
    """nodes n_c and weights (sum 1) for <f(n_c0 + delta)>, delta ~ N(0, sig) truncated at +/-KTRUNC sig"""
    a, b = -KTRUNC * sig, KTRUNC * sig
    d0 = -nc0
    pdf = lambda d: np.exp(-0.5 * (d / sig) ** 2)
    if a < d0 < b:
        nodes, wts = [], []
        for side, L in ((-1, d0 - a), (+1, b - d0)):
            tm = np.sqrt(L)
            t = 0.5 * tm * (_gl_t + 1); w = 0.5 * tm * _gl_w
            d = d0 + side * t ** 2
            nodes.append(d); wts.append(w * 2 * t * pdf(d))
        d = np.concatenate(nodes); w = np.concatenate(wts)
    else:
        d = 0.5 * (b - a) * _gl_t + 0.5 * (b + a); w = 0.5 * (b - a) * _gl_w * pdf(d)
        # a finer rule for the smooth case, so both branches have comparable accuracy
        d2 = np.concatenate([0.5 * (d0x - a0) * _gl_t + 0.5 * (d0x + a0) for a0, d0x in ((a, 0.0), (0.0, b))])
        w2 = np.concatenate([0.5 * (d0x - a0) * _gl_w for a0, d0x in ((a, 0.0), (0.0, b))]) * pdf(d2)
        d, w = d2, w2
    return nc0 + d, w / w.sum()

# ---- validation
v_g = gauss_nodes(0.0); v_g2 = gauss_nodes(1e-3)   # nc0 = 0 sits exactly on the split point; 1e-3 m^-2 checks the branch
m_half = np.sum(v_g[1] * np.sqrt(np.abs(v_g[0])))
ex_half = np.sqrt(SIG) * 2 ** 0.25 * gamma(0.75) / np.sqrt(np.pi)
m_mhalf = np.sum(v_g2[1] / np.sqrt(np.abs(v_g2[0])))
ex_mhalf = 2 ** -0.25 * gamma(0.25) / np.sqrt(np.pi) / np.sqrt(SIG)
trunc = 1 - __import__("scipy").special.erf(KTRUNC / np.sqrt(2))
r1, r2 = abs(m_half / ex_half - 1), abs(m_mhalf / ex_mhalf - 1)
tolv = 10 * trunc + 1e-6
P(f"VALIDATION Gaussian edge quadrature at n_c0 = 0 (sigma = n_puddle = {SIG*1e-4:.1e} cm^-2, {2*MQ} nodes, +/-{KTRUNC:g} sigma):")
P(f"  <|n|^1/2>  = {m_half:.8e} vs exact sigma^1/2 2^1/4 Gamma(3/4)/sqrt(pi) = {ex_half:.8e} (rel. err {r1:.1e})")
P(f"  <|n|^-1/2> = {m_mhalf:.8e} vs exact sigma^-1/2 2^-1/4 Gamma(1/4)/sqrt(pi) = {ex_mhalf:.8e} (rel. err {r2:.1e})")
P(f"  tolerance 10 x truncated mass ({trunc:.1e}) + 1e-6 = {tolv:.1e} -> {'PASS' if max(r1, r2) < tolv else 'FAIL'}")

# ---- model pieces at a given contact density (n_c no longer comes from n_edge inside the junction)
_jc = {}
def _lan(args):
    nc, ng, lam = args
    RL, _ = bj.landauer(nc, ng, lam)
    return RL - bj.sharvin(ng)
def junction_nc(model, nc, ng, lam):
    key = (model, float(nc), float(ng), lam)
    if key not in _jc:
        _jc[key] = _lan((nc, ng, lam)) if model == "ballistic" else bj.r_extra_diff(nc, ng, lam)
    return _jc[key]
JC_FILE = "/tmp/i1_gauss_edge_junction_cache.pkl"   # scratch only, not in the repo
def prefill(pairs, lam, pool):
    import pickle
    if not _jc and os.path.exists(JC_FILE): _jc.update(pickle.load(open(JC_FILE, "rb")))
    todo = [(float(nc), float(ng), lam) for nc, ng in pairs if ("ballistic", float(nc), float(ng), lam) not in _jc]
    todo = list(dict.fromkeys(todo))
    for a, r in zip(todo, pool.map(_lan, todo, chunksize=8)):
        _jc[("ballistic",) + a] = r
    pickle.dump({k: v for k, v in _jc.items() if k[0] == "ballistic"}, open(JC_FILE, "wb"))

def rc_strip(model, nc, ng, rho, lam, Lc):
    return hh.r_mg_ladder(rho, 1 / bj.sig(nc), Lc) * 1e6 + junction_nc(model, nc, ng, lam)

def rc_avg(model, ng, rho, lam, Lc, rule="G"):
    nc0 = bj.n_edge(DV, ng)
    ncs, w = gauss_nodes(nc0)
    R = np.array([rc_strip(model, nc, ng, rho, lam, Lc) for nc in ncs])
    if rule == "G":
        if np.any(R <= 0):       # a strip with R_c <= 0 has no parallel-conductance meaning: flag, do not clip
            return np.nan, int(np.sum(R <= 0))
        return 1 / np.sum(w / R), 0
    return np.sum(w * R), int(np.sum(R <= 0))

def channel_ngs(vg):
    if vg == V0: return (-n_puddle, n_puddle)
    ng = CG * (vg - V0) / e
    if abs(ng) < n_puddle: ng = np.sign(vg - V0) * n_puddle
    return (ng,)

def curve(model, rho, lam, Lc, vgs, rule="G"):
    out, neg = [], 0
    for vg in vgs:
        vals = [rc_avg(model, g, rho, lam, Lc, rule) for g in channel_ngs(vg)]
        out.append(np.mean([v[0] for v in vals])); neg += sum(v[1] for v in vals)
    return np.array(out), neg

NG_PASSI = -2e16
def fit_rho(model, lam, Lc):
    """rho_c from Passi -40 V with the parallel rule; bracket 1e-11...1e-5 m^2 (fits land near 2-4e-10 m^2).
    If a strip at -40 V has R_c <= 0 inside the bracket, the series rule is used for the fit (recorded)."""
    for rule in ("G", "R"):
        f = lambda lr: rc_avg(model, NG_PASSI, 10 ** lr, lam, Lc, rule)[0] - hh.PASSI_M40
        try:
            return 10 ** brentq(f, -11, -5, xtol=1e-7), rule
        except ValueError:
            continue
    raise ValueError("no rho_c fit")
def passi_ratio(model, rho, lam, Lc):
    return np.mean([rc_avg(model, s * n_puddle, rho, lam, Lc)[0] for s in (-1, 1)]) / hh.PASSI_M40

# ---- data
_L = [l for l in open(os.path.join(I6, "malec2011_fig3b_digitised.csv")) if not l.startswith("#")]
_H = _L[0].strip().split(",")
D = {h: np.array([float(l.strip().split(",")[i] or "nan") for l in _L[1:]]) for i, h in enumerate(_H)}
VG, R_d = D["Vg_V"], D["R_c_kOhm"]
d_norm = R_d / R_d[0]
ipk = int(np.argmax(R_d)); DPK = d_norm[ipk]
VX = np.arange(VG[-1] + 5.0, 250.01, 5.0)
ALLV = np.concatenate([VG, VX])

if __name__ == "__main__":
    ref = {(r["model"], round(float(r["lam_nm"])), round(float(r["Lc_um"]), 1)): r
           for r in csv.DictReader(open(os.path.join(HERE, "malec_dv_recal_results.csv")))}
    P(""); P(f"DV* = {DV:+.4f} eV, V0 = {V0:g} V, sigma_n = n_puddle. Data peak {VG[ipk]:.1f} V, ratio {DPK:.2f}.")
    P("model | lambda | L_c | rho_c (Ohm.cm^2) | RMS log err G-rule (12-02 flat window) | global peak V_g, ratio (G) [contact-side max, V_g >= 100 V] | "
      "RMS / peak V_g, ratio (R-rule, series bracket) | Passi CNP/-40V (2.64) | strips R<=0")
    rows, curvesG, curvesR = [], {}, {}
    ctx = mp.get_context("fork")
    with ctx.Pool(2) as pool:
        for lam in hh.LAMS:
            pairs = []
            for vg in list(ALLV):
                for g in channel_ngs(vg):
                    pairs += [(nc, g) for nc in gauss_nodes(bj.n_edge(DV, g))[0]]
            for g in (NG_PASSI, -n_puddle, n_puddle):
                pairs += [(nc, g) for nc in gauss_nodes(bj.n_edge(DV, g))[0]]
            prefill(pairs, lam, pool)
            for model in ("ballistic", "diffusive"):
                for Lc in hh.LCS:
                    rho, fit_rule = fit_rho(model, lam, Lc)
                    mG, negG = curve(model, rho, lam, Lc, ALLV, "G")
                    mR, negR = curve(model, rho, lam, Lc, ALLV, "R")
                    res = {}
                    for rule, m in (("G", mG), ("R", mR)):
                        mn = m / m[0]; nd = len(VG)
                        err = float(np.sqrt(np.mean(np.log(mn[:nd] / d_norm) ** 2)))
                        if not np.all(np.isfinite(mn)):
                            res[rule] = (mn, float("nan"), float("nan"), float("nan"), float("nan"), float("nan")); continue
                        k = int(np.argmax(mn))
                        cw = ALLV >= 100.0; kc = int(np.argmax(np.where(cw, mn, -np.inf)))
                        res[rule] = (mn, err, ALLV[k], mn[k], ALLV[kc], mn[kc])
                    mnG, errG, pvG, prG, cvG, crG = res["G"]
                    _, errR, pvR, prR, _, _ = res["R"]
                    pr = passi_ratio(model, rho, lam, Lc)
                    pos_ok = abs(pvG - VG[ipk]) <= 20
                    h_ok = 0.5 <= prG / DPK <= 2
                    old = ref.get((model, round(lam * 1e9), round(Lc * 1e6, 1)))
                    rows.append(dict(model=model, lam_nm=lam * 1e9, Lc_um=Lc * 1e6, DV_eV=DV, rho_c_Ohm_cm2=rho * 1e4, rho_fit_rule=fit_rule,
                                     rms_G=errG, rms_flat_1202=float(old["rms_log_err"]) if old else float("nan"),
                                     peak_Vg_G=pvG, peak_ratio_G=prG, rms_R=errR, peak_Vg_R=pvR, peak_ratio_R=prR,
                                     contact_peak_Vg_G=cvG, contact_peak_ratio_G=crG,
                                     contact_peak_is_local_max=int(np.isfinite(cvG) and cvG > 100.0 and cvG < ALLV[-1]),
                                     passi_cnp_ratio=pr, strips_Rc_le_0=negG, peak_pos_pass=int(pos_ok),
                                     peak_height_pass=int(h_ok)))
                    curvesG[(model, lam, Lc)] = mnG; curvesR[(model, lam, Lc)] = res["R"][0]
                    P(f"  {model:9s} | {lam*1e9:2.0f} nm | {Lc*1e6:4.1f} um | {rho*1e4:.3e} | {errG:.3f} ({rows[-1]['rms_flat_1202']:.3f}) | "
                      f"{pvG:6.1f}, {prG:5.2f} [V_g>=100 max {cvG:6.1f}, {crG:5.2f}] | {errR:.3f} / {pvR:6.1f}, {prR:5.2f} | {pr:5.2f} | {negG}"
                      + ("  POSITION PASS" if pos_ok else "") + ("  HEIGHT PASS" if h_ok else ""))
            P(f"  [lambda {lam*1e9:.0f} nm done; {len(_jc)} junction evaluations cached]")

    P(""); P("Summary per model: best RMS (G) | peak position within 20 V of 120 V | height within 2x of 5.54 | both | Passi range")
    for model in ("ballistic", "diffusive"):
        sel = [r for r in rows if r["model"] == model]
        b = min([r for r in sel if np.isfinite(r["rms_G"])], key=lambda r: r["rms_G"])
        P(f"  {model:9s}: best RMS {b['rms_G']:.3f} (lambda {b['lam_nm']:.0f} nm, L_c {b['Lc_um']:g} um; 12-02 same case {b['rms_flat_1202']:.3f}) | "
          f"position {sum(r['peak_pos_pass'] for r in sel)}/{len(sel)} | height {sum(r['peak_height_pass'] for r in sel)}/{len(sel)} | "
          f"both {sum(r['peak_pos_pass'] and r['peak_height_pass'] for r in sel)}/{len(sel)} | "
          f"global peak V_g {np.nanmin([r['peak_Vg_G'] for r in sel]):.1f}-{np.nanmax([r['peak_Vg_G'] for r in sel]):.1f} V | "
          f"contact-side max V_g {np.nanmin([r['contact_peak_Vg_G'] for r in sel]):.1f}-{np.nanmax([r['contact_peak_Vg_G'] for r in sel]):.1f} V | "
          f"G-rule invalid (strip R<=0) {sum(1 for r in sel if r['strips_Rc_le_0'])}/{len(sel)} | "
          f"Passi {min(r['passi_cnp_ratio'] for r in sel):.2f}-{max(r['passi_cnp_ratio'] for r in sel):.2f}")

    with open(os.path.join(HERE, "malec_gauss_edge_results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
        for r in rows: w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    with open(os.path.join(HERE, "malec_gauss_edge_curves.csv"), "w", newline="") as fh:
        keys = sorted(curvesG)
        fh.write("# I1 2026-12-04 model curves R_c(V_g)/R_c(-92.5 V); G = parallel (conductance) average, R = series average over the Gaussian contact-edge density\n")
        fh.write("Vg_V,data_norm," + ",".join(f"{m}_lam{l*1e9:.0f}_Lc{c*1e6:g}_{r}" for (m, l, c) in keys for r in "GR") + "\n")
        for i, v in enumerate(ALLV):
            dv = f"{d_norm[i]:.6g}" if i < len(VG) else ""
            fh.write(f"{v:g},{dv}," + ",".join(f"{cv[k][i]:.6g}" for k in keys for cv in (curvesG, curvesR)) + "\n")
    open(os.path.join(HERE, "malec_gauss_edge_transcript.txt"), "w").write("\n".join(T) + "\n")
    print("\n".join(T))

    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, lam in zip(axs, hh.LAMS):
        ax.fill_between(VG, D["R_min_kOhm"] / R_d[0], D["R_max_kOhm"] / R_d[0], color="0.85", label="Malec 2011 Fig. 3B, 4 fields (spread)")
        ax.plot(VG, d_norm, "k.", ms=3, label="Malec 2011 Fig. 3B (digitised, median)")
        for j, model in enumerate(("ballistic", "diffusive")):
            for Lc, ls in zip(hh.LCS, (":", "-", "--")):
                ax.plot(ALLV, curvesG[(model, lam, Lc)], color=f"C{j}", ls=ls, lw=1.2, label=f"{model}, L_c = {Lc*1e6:g} µm (parallel avg)")
            ax.plot(ALLV, curvesR[(model, lam, hh.LCS[-1])], color=f"C{j}", ls="-.", lw=0.8, alpha=0.6,
                    label=f"{model}, L_c = 10 µm (series avg)")
        ax.axvline(V0, color="0.5", lw=0.7); ax.axvline(VPK, color="0.5", lw=0.7, ls="--"); ax.axvspan(VG[-1], ALLV[-1], color="0.95")
        ax.set_yscale("log"); ax.set_xlabel("V_g (V), Malec gate"); ax.set_title(f"λ = {lam*1e9:.0f} nm (shaded: beyond data)", fontsize=9)
    axs[0].set_ylabel("R_c(V_g) / R_c(−92.5 V)"); axs[0].legend(fontsize=5.5)
    fig.suptitle(f"I1 2026-12-04: Malec 2011 Fig. 3B vs model with Gaussian contact-edge puddles (σ_n = n_puddle), DV* = {DV:+.3f} eV, CNP +85 V", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "malec_gauss_edge.png"), dpi=150)
