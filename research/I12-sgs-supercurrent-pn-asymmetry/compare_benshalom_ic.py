"""I12 experiment 2 (2026-12-22): digitise Ben Shalom 2016 supercurrent / normal-state data and
compare with the 12-21 no-refit prediction (ic_sweep.csv, unchanged).

Source: M. Ben Shalom et al., Nat. Phys. 12, 318 (2016), arXiv:1504.03286v2
(https://arxiv.org/abs/1504.03286). The arXiv PDF was rendered in the built-in browser's PDF viewer
(86 % zoom, 1211x908 pane) and the figure panels were saved as lossless PNG crops (1:1 screen pixels):
  benshalom2016_fig1b_crop.png  Fig. 1b, R_n(dV_g) at 20 K, W = 5 um; hole side shows only L = 0.25 / 0.15 um
                                (red = 0.25 um); electron side: all four L overlap within line width (caption)
  benshalom2016_fig2b_crop.png  Fig. 2b, |V_b|(I, dV_g) colour map, L = 0.25 um device of Fig. 1
                                (black = zero-resistance state; its half-width is I_c)
  benshalom2016_fig2c_crop.png  Fig. 2c, I_cR_n in units of Delta/e, L = 0.3 um, W = 6.5 um, 10 mK
dV_g is counted from the NP in the paper (12-19 check), the same gate zero B as the model.

Digitisation: axes calibrated on tick-label centroids (offsets/scales below); +-1 px uncertainty.

ONE validation: Fig. 1b dashed 'Ballistic' curve is exactly R_Q = h/(4 e^2 N), N = int(2W/lambda_F),
W = 5 um, n = C_g dV_g with C_g = 5e10 cm^-2/V (paper). Digitised dash centroids vs R_Q must agree
within 1.5 px (4.4 Ohm) RMS, which checks the Fig. 1b calibration that the R_n ratios rest on.

Outputs: benshalom2016_fig2b_Ic_digitised.csv, benshalom2016_fig1b_Rn_digitised.csv,
benshalom2016_fig2c_IcRn_digitised.csv, digitisation_validation.csv, ic_data_comparison.csv,
ic_fp_period_comparison.csv, ic_vs_benshalom.png  (stdout -> compare_benshalom_ic.log)
"""
import csv, os
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda f: os.path.join(HERE, f)
SRC = "Ben Shalom et al., Nat. Phys. 12, 318 (2016), arXiv:1504.03286v2"
H, E = 6.62607015e-34, 1.602176634e-19


def img(name):
    return np.array(Image.open(P(name)).convert("RGB")).astype(float)


def write(name, header, rows, comments):
    with open(P(name), "w", newline="") as f:
        for c in comments:
            f.write("# " + c + "\n")
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def running_mean(x, y, xc, half=0.5):
    m = np.abs(x - xc) <= half + 1e-9
    return np.nan if m.sum() == 0 else float(np.mean(y[m]))


# ---------------- Fig. 1b: R_n(dV_g) ----------------
a = img("benshalom2016_fig1b_crop.png")
r, g, b = a[..., 0], a[..., 1], a[..., 2]
s, sat = a.sum(2), a.max(2) - a.min(2)
X0_1B, SX_1B, Y0_1B, SY_1B = 112.6, 4.73, 230.6, 340.3   # px at 0 V, px/V, px at 0 kOhm, px/kOhm


def centroid(mask, x, ylo, yhi, wt):
    ys = np.arange(ylo, yhi)
    m = mask[ylo:yhi, x]
    if not m.any():
        return np.nan
    w = wt[ylo:yhi, x] * m
    return float((ys * w).sum() / w.sum())


red = (r - b > 12) & (s < 640)
line = (sat > 8) & (s < 660)
dark = 765 - s
rn = []
for x in range(36, 260):
    V = (x - X0_1B) / SX_1B
    if V < -8:      # 0.25 and 0.15 um curves overlap (purple) -> any coloured line pixel
        y = centroid(line, x, 120, 229, dark)
    elif V < -0.6:  # red = L 0.25 um
        y = centroid(red, x, 60, 230, dark)
    elif V > 1.5:   # electron side: four L overlap; window below the inset
        y = centroid(line, x, 150, 229, dark)
    else:
        continue
    if np.isfinite(y):
        rn.append((V, (Y0_1B - y) / SY_1B * 1e3))
rn = np.array(rn)
write("benshalom2016_fig1b_Rn_digitised.csv", ["dVg_V", "Rn_Ohm"], [(f"{v:.3f}", f"{R:.1f}") for v, R in rn],
      [SRC + ", Fig. 1b (20 K, W = 5 um). Hole side: L = 0.25 um (red; overlaps 0.15 um below -8 V).",
       "Electron side: all four L overlap (caption). Digitised 2026-12-22 from the arXiv PDF in the built-in browser,",
       f"calibration x = {X0_1B} + {SX_1B} px/V, y = {Y0_1B} - {SY_1B} px/kOhm; +-1 px = +-0.21 V, +-2.9 Ohm.",
       "Intensity-weighted line centroid per pixel column."])

# validation: dashed ballistic curve vs exact R_Q
gray = (sat < 6) & (s < 600)
val = []
for x in range(125, 256):
    V = (x - X0_1B) / SX_1B
    ys = np.where(gray[205:229, x])[0] + 205          # dashes sit at 214-226 px; '20 K' text is above 200 px
    if len(ys) == 0 or len(ys) > 3:
        continue
    w = dark[ys, x]
    yc = float((ys * w).sum() / w.sum())
    n = 5e10 * V * 1e4                                   # m^-2
    lam = 2 * np.pi / np.sqrt(np.pi * n)
    N = int(2 * 5e-6 / lam)
    RQ = H / E ** 2 / (4 * N)
    val.append((V, (Y0_1B - yc) / SY_1B * 1e3, RQ, Y0_1B - yc - RQ / 1e3 * SY_1B))
val = np.array(val)
rms_px = float(np.sqrt(np.mean(val[:, 3] ** 2)))
VAL_PASS = rms_px <= 1.5
write("digitisation_validation.csv", ["dVg_V", "R_dash_digitised_Ohm", "R_Q_exact_Ohm", "residual_px"],
      [(f"{v[0]:.2f}", f"{v[1]:.1f}", f"{v[2]:.1f}", f"{v[3]:.2f}") for v in val],
      ["Validation: Fig. 1b dashed 'Ballistic' = h/(4e^2 N), N = int(2W/lambda_F), W 5 um, C_g 5e10 cm^-2/V.",
       f"RMS residual {rms_px:.2f} px (threshold 1.5 px) -> {'PASS' if VAL_PASS else 'FAIL'}"])
print(f"VALIDATION Fig.1b ballistic dashes vs exact R_Q: {len(val)} dashes, RMS residual {rms_px:.2f} px "
      f"({rms_px / SY_1B * 1e3:.1f} Ohm), max {np.max(np.abs(val[:, 3])):.2f} px -> {'PASS' if VAL_PASS else 'FAIL'}")

# ---------------- Fig. 2b: I_c(dV_g) of the L = 0.25 um device ----------------
a = img("benshalom2016_fig2b_crop.png")
br = a.sum(2)
X0_2B, SX_2B, Y0_2B, SY_2B = 157.25, 20.6, 97.3, 11.9   # px at I=0, px/uA, px at 0 V, px/V
XL, XR = 56, 258                                         # map frame
ic = []
for y in range(40, 242):
    c = int(round(X0_2B))
    row = br[y]
    V = (Y0_2B - y) / SY_2B
    if row[c] > 150:          # pinch-off pixel at the NP: I_c below resolution
        ic.append((V, 0.0, 0))
        continue
    L = c
    while L > XL and row[L - 1] < 150:
        L -= 1
    R = c
    while R < XR and row[R + 1] < 150:
        R += 1
    clipped = int(L <= XL + 1 or R >= XR - 1)
    ic.append((V, (R - L + 1) / 2 / SX_2B, clipped))
ic = np.array(ic)[::-1]
write("benshalom2016_fig2b_Ic_digitised.csv", ["dVg_V", "Ic_uA", "clipped_at_frame"],
      [(f"{v:.3f}", f"{i:.3f}", int(cl)) for v, i, cl in ic],
      [SRC + ", Fig. 2b: |V_b|(I, dV_g), L = 0.25 um, W = 5 um (device of Fig. 1); I_c = half-width of the",
       "black zero-resistance region (brightness sum < 150 of 765). Digitised 2026-12-22 (built-in browser PDF viewer).",
       f"Calibration: I = (x - {X0_2B}) / {SX_2B} px/uA, dV_g = ({Y0_2B} - y) / {SY_2B} px/V; +-1 px = +-0.05 uA, +-0.08 V.",
       "clipped = 1: black region reaches the +-4.9 uA frame (dV_g > +3.0 V), so I_c is only a lower bound there."])

# ---------------- Fig. 2c: I_cR_n (L = 0.3 um) ----------------
a = img("benshalom2016_fig2c_crop.png")
r, g, b = a[..., 0], a[..., 1], a[..., 2]
X0_2C, SX_2C, Y0_2C, SY_2C = 152.6, 10.25, 216.8, 132.3
blue = (b - r > 50) & (b - g > 30)
icrn = []
for x in range(52, 272):
    yc = centroid(blue, x, 152, 216, b - r)
    if np.isfinite(yc):
        icrn.append(((x - X0_2C) / SX_2C, (Y0_2C - yc) / SY_2C))
icrn = np.array(icrn)
write("benshalom2016_fig2c_IcRn_digitised.csv", ["dVg_V", "IcRn_over_Delta"], [(f"{v:.3f}", f"{q:.4f}") for v, q in icrn],
      [SRC + ", Fig. 2c, I_cR_n in units of Delta/e, L = 0.3 um, W = 6.5 um, 10 mK (lower blue curve).",
       f"Digitised 2026-12-22; calibration x = {X0_2C} + {SX_2C} px/V, y = {Y0_2C} - {SY_2C} px/unit; +-1 px = +-0.1 V, +-0.008."])

# ---------------- model (12-21, unchanged) ----------------
mod = {}
with open(P("ic_sweep.csv")) as f:
    for row in csv.DictReader(f):
        mod.setdefault(row["model"], []).append(row)
MODELS = {}
for k, rows in mod.items():
    V = np.array([float(q["dVg_V"]) for q in rows])
    MODELS[k] = dict(V=V,
                     Ic=np.array([float(q["Ic_uA_per_um"]) for q in rows]) * 5.0,      # W = 5 um
                     RN=np.array([float(q["RN_W_Ohm_um"]) for q in rows]) / 5.0,
                     q=np.array([float(q["eIcRN_over_Delta"]) for q in rows]),
                     sIc=np.array([float(q["step_Ic_uA_per_um"]) for q in rows]) * 5.0,
                     sRN=np.array([float(q["step_RN_W_Ohm_um"]) for q in rows]) / 5.0,
                     sq=np.array([float(q["step_eIcRN_over_Delta"]) for q in rows]))

# ---------------- comparisons ----------------
Vd, Icd, cl = ic[:, 0], ic[:, 1], ic[:, 2]
ok = cl == 0
rows_out = []
print("\nI_c(-)/I_c(+), 1 V running means, |dV_g| in V")
print(" |dV|  data_direct(Fig2b)  data_composite(Fig2c*Fig1b)  Rn(-)/Rn(+)data  alpha(-)/alpha(+)data | "
      "model srcNb: Ic  GN^-1  q | S3abest: Ic | step srcNb: Ic")
for dv in [1.0, 1.5, 2.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0]:
    d_dir = np.nan
    if dv + 0.5 <= 2.95:   # electron side unclipped only to +2.95 V
        d_dir = running_mean(Vd[ok], Icd[ok], -dv) / running_mean(Vd[ok], Icd[ok], dv)
    rr = running_mean(rn[:, 0], rn[:, 1], -dv) / running_mean(rn[:, 0], rn[:, 1], dv) if dv >= 2.0 else np.nan
    aa = np.nan
    if dv <= 8.0:
        aa = running_mean(icrn[:, 0], icrn[:, 1], -dv) / running_mean(icrn[:, 0], icrn[:, 1], dv)
    d_comp = aa / rr if np.isfinite(aa) and np.isfinite(rr) else np.nan
    m = {}
    for k, M in MODELS.items():
        m[k] = (running_mean(M["V"], M["Ic"], -dv) / running_mean(M["V"], M["Ic"], dv),
                running_mean(M["V"], M["RN"], -dv) / running_mean(M["V"], M["RN"], dv),
                running_mean(M["V"], M["q"], -dv) / running_mean(M["V"], M["q"], dv),
                running_mean(M["V"], M["sIc"], -dv) / running_mean(M["V"], M["sIc"], dv),
                running_mean(M["V"], M["sRN"], -dv) / running_mean(M["V"], M["sRN"], dv))
    A, B = m["derived_srcNb"], m["derived_S3abest"]
    print(f" {dv:4.1f}  {d_dir:8.3f}  {d_comp:10.3f}  {rr:8.2f}  {aa:8.3f} | {A[0]:.3f} {A[1]:.2f} {A[2]:.3f} | {B[0]:.3f} | {A[3]:.3f} (step RN {A[4]:.2f})")
    rows_out.append([dv, d_dir, d_comp, rr, aa, A[0], A[1], A[2], B[0], B[1], B[2], A[3], A[4], B[3], B[4]])
write("ic_data_comparison.csv",
      ["abs_dVg_V", "data_Ic_ratio_direct_fig2b", "data_Ic_ratio_composite", "data_Rn_ratio_fig1b",
       "data_IcRn_ratio_fig2c", "srcNb_Ic_ratio", "srcNb_RN_ratio", "srcNb_IcRN_ratio",
       "S3a_Ic_ratio", "S3a_RN_ratio", "S3a_IcRN_ratio", "step_srcNb_Ic_ratio", "step_srcNb_RN_ratio",
       "step_S3a_Ic_ratio", "step_S3a_RN_ratio"],
      [[f"{v:.4f}" if isinstance(v, float) else v for v in r_] for r_ in rows_out],
      ["All ratios = quantity(-|dV_g|)/quantity(+|dV_g|), 1 V running means. direct = Fig. 2b (L 0.25 um, same device);",
       "composite = [I_cR_n ratio, Fig. 2c, L 0.3 um] / [R_n ratio, Fig. 1b, L 0.25 um] (two devices; labelled as such).",
       "Model: ic_sweep.csv of 2026-12-21, unchanged (W = 5 um)."])

# absolute scale
for dv in [-10.0, -5.0, -2.5, 2.5]:
    print(f"absolute I_c at {dv:+.1f} V: data {running_mean(Vd[ok], Icd[ok], dv):.2f} uA, model srcNb "
          f"{running_mean(MODELS['derived_srcNb']['V'], MODELS['derived_srcNb']['Ic'], dv):.1f} uA")
for dv in [-10.0, -5.0, -2.5, 2.5, 5.0, 10.0]:
    print(f"absolute R_n at {dv:+.1f} V: data {running_mean(rn[:, 0], rn[:, 1], dv):.0f} Ohm, model srcNb "
          f"{running_mean(MODELS['derived_srcNb']['V'], MODELS['derived_srcNb']['RN'], dv):.0f} Ohm, step "
          f"{running_mean(MODELS['derived_srcNb']['V'], MODELS['derived_srcNb']['sRN'], dv):.0f} Ohm")


# ---------------- hole-side FP period of I_c (metric b) ----------------
def fp_peaks(V, y, lo=-12.0, hi=-1.5, smooth=0.35):
    m = (V >= lo) & (V <= hi)
    V, y = V[m], y[m]
    o = np.argsort(V)
    V, y = V[o], y[o]
    grid = np.arange(lo, hi + 1e-9, 0.02)
    yi = np.interp(grid, V, y)
    k = int(round(smooth / 0.02)) | 1
    ys = np.convolve(yi, np.ones(k) / k, mode="same")
    res = ys - np.polyval(np.polyfit(grid, ys, 2), grid)
    pk = [grid[i] for i in range(k, len(grid) - k) if res[i] == res[i - k // 2:i + k // 2 + 1].max() and res[i] > 0]
    return np.array(pk)


pd_ = fp_peaks(Vd[ok], Icd[ok])
fp_rows = []
print("\nHole-side I_c maxima (quadratic-detrended, 0.35 V smoothing, window -12...-1.5 V)")
print(" data Fig.2b peaks:", np.round(pd_, 2), " spacings:", np.round(np.diff(pd_), 2))
for k, M in MODELS.items():
    pm = fp_peaks(M["V"], M["Ic"])
    print(f" {k} peaks:", np.round(pm, 2), " spacings:", np.round(np.diff(pm), 2))
    for i in range(len(pd_) - 1):
        mid = 0.5 * (pd_[i] + pd_[i + 1])
        sd = pd_[i + 1] - pd_[i]
        j = np.argmin(np.abs(0.5 * (pm[:-1] + pm[1:]) - mid)) if len(pm) > 1 else None
        sm = (pm[j + 1] - pm[j]) if j is not None else np.nan
        fp_rows.append([k, f"{mid:.2f}", f"{sd:.2f}", f"{sm:.2f}", f"{sm / sd - 1:+.3f}"])
write("ic_fp_period_comparison.csv", ["model", "data_midpoint_dVg_V", "data_spacing_V", "model_spacing_nearest_V", "rel_dev"],
      fp_rows, ["Hole-side I_c maxima spacing: Fig. 2b (L 0.25 um) vs 12-21 model; same detrend/peak finder for both."])
for k in MODELS:
    dev = np.array([float(r_[4]) for r_ in fp_rows if r_[0] == k])
    print(f" {k}: spacing within 15 % at {np.sum(np.abs(dev) <= 0.15)}/{len(dev)} data intervals; "
          f"median rel dev {np.median(dev):+.3f}")

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
M = MODELS["derived_srcNb"]; S = MODELS["derived_S3abest"]
ax[0].semilogy(Vd[ok], Icd[ok], "k.", ms=3, label="Ben Shalom Fig. 2b (L 0.25 µm)")
ax[0].semilogy(Vd[~ok], Icd[~ok], "kx", ms=3, label="data, frame-clipped (lower bound)")
ax[0].semilogy(M["V"], M["Ic"], "C0", lw=1, label="derived profile, src Nb (no refit)")
ax[0].semilogy(S["V"], S["Ic"], "C1", lw=1, label="derived profile, S3a-best")
ax[0].semilogy(M["V"], M["sIc"], "C2--", lw=1, label="abrupt step, src Nb")
ax[0].set_xlim(-13, 6); ax[0].set_ylim(0.03, 300)
ax[0].set_xlabel("ΔV_g (V)"); ax[0].set_ylabel("I_c (µA), W = 5 µm"); ax[0].legend(fontsize=7)
ax[0].set_title("absolute I_c (model at Δ = 1.5 meV, T = 0)")
ax[1].semilogy(rn[:, 0], rn[:, 1], "k.", ms=3, label="Ben Shalom Fig. 1b (20 K)")
ax[1].semilogy(M["V"], M["RN"], "C0", lw=1, label="derived, src Nb")
ax[1].semilogy(S["V"], S["RN"], "C1", lw=1, label="derived, S3a-best")
ax[1].semilogy(M["V"], M["sRN"], "C2--", lw=1, label="abrupt step, src Nb")
ax[1].set_xlim(-17, 20); ax[1].set_xlabel("ΔV_g (V)"); ax[1].set_ylabel("R_n (Ω)"); ax[1].legend(fontsize=7)
ax[1].set_title("normal-state R_n, same device")
c = np.array(rows_out, dtype=float)
ax[2].plot(c[:, 0], c[:, 1], "ks", label="data direct (Fig. 2b)")
ax[2].plot(c[:, 0], c[:, 2], "k^", mfc="none", label="data composite (2c/1b)")
ax[2].plot(c[:, 0], c[:, 5], "C0o-", label="derived src Nb")
ax[2].plot(c[:, 0], c[:, 8], "C1o-", label="derived S3a-best")
ax[2].plot(c[:, 0], c[:, 11], "C2s--", label="abrupt step src Nb")
ax[2].set_yscale("log"); ax[2].set_xlabel("|ΔV_g| (V)"); ax[2].set_ylabel("I_c(−)/I_c(+)")
ax[2].legend(fontsize=7); ax[2].set_title("p/n ratio")
fig.suptitle("I12: no-refit prediction vs " + SRC, fontsize=9)
fig.tight_layout(); fig.savefig(P("ic_vs_benshalom.png"), dpi=150)
print("\nwrote ic_vs_benshalom.png")
