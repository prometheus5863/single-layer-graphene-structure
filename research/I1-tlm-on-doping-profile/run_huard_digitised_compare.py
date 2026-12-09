"""I1 experiment 11 (2026-12-09): digitised Huard 2008 Fig. 2a/4 vs the 12-05 no-refit model.

Data:  huard2008_fig2a_fig4_digitised.csv (digitised today, see its header).
Model: asym_dvstar_gauss_results.csv (12-05, DV* = -0.172 eV, ballistic lambda 5 nm,
       2D Gaussian puddles, parallel rule; dR = R_c(+|n|) - R_c(-|n|) per contact, Ohm.um).
No model parameter is refitted; src/ is not imported or edited (nothing is recomputed).

Mapping. Huard Eq. 1: R_odd = [R(+) - R(-)]/2 of an invasive-probe section. A section between
two invasive probes contains two contact-edge p-n junctions (exit from probe a, entry to probe b),
so the per-junction e-h difference is [R(+) - R(-)]/2 * w = R_odd * w, the quantity plotted in
Fig. 2a and (identically, see the CSV header) as "r" in Fig. 4. The model dR is per contact,
i.e. one junction plus the under-contact TLM ladder. So model dR is compared with R_odd*w.
The 12-07 kill rule: digitised R_odd*w off the no-refit model by > 2x over 1.2-7e12 cm^-2
at both L_c. Data exist only to 4.4e12, so the test runs over the overlap 1.2-4.4e12.

Validation (one, exact): the dashed 'theoretical min' in Fig. 4 is Eq. 3, A * n^-1/2.
Its digitised log-log slope must be -0.5 within 0.02 (n = 0.4-5.5e12).
"""
import csv, os
import numpy as np
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg-hvg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
H_4E2 = 6.62607015e-34 / (4 * 1.602176634e-19 ** 2)  # h/4e^2, Ohm


def eq3(n12):
    """Huard Eq. 3 bound 2.06 h/4e^2 n^-1/2 in Ohm.um, n in 1e12 cm^-2."""
    n_um2 = n12 * 1e12 * 1e-8  # cm^-2 -> um^-2
    return 2.06 * H_4E2 / np.sqrt(n_um2)


def load_data():
    rows = [r for r in csv.reader(l for l in open(os.path.join(HERE, "huard2008_fig2a_fig4_digitised.csv"))
                                   if not l.startswith("#"))][1:]
    out = {}
    for fig, ser, n, med, lo, hi, npix in rows:
        out.setdefault((fig, ser), []).append((float(n), float(med), float(lo), float(hi)))
    return {k: np.array(v) for k, v in out.items()}


def load_model():
    rows = [r for r in csv.reader(l for l in open(os.path.join(HERE, "asym_dvstar_gauss_results.csv"))
                                   if not l.startswith("#"))]
    hdr, body = rows[0], rows[1:]
    i = {h: k for k, h in enumerate(hdr)}
    m = {}
    for r in body:
        m.setdefault(float(r[i["Lc_um"]]), []).append((float(r[i["n_abs_cm2"]]) / 1e12, float(r[i["dR_parallel"]])))
    return {k: np.array(v) for k, v in m.items()}


def window_mean(arr, n0, half=0.15):
    sel = np.abs(arr[:, 0] - n0) <= half + 1e-9
    return arr[sel, 1].mean() if sel.any() else np.nan


def main():
    log = []
    p = lambda s="": (print(s), log.append(s))
    D, M = load_data(), load_model()

    # ---- validation: Eq. 3 shape of the dashed curve
    b = D[("fig4", "bound")]
    sel = (b[:, 0] >= 0.4) & (b[:, 0] <= 5.5)
    slope, icpt = np.polyfit(np.log(b[sel, 0]), np.log(b[sel, 1]), 1)
    ok = abs(slope + 0.5) <= 0.02
    p(f"VALIDATION Fig.4 dashed curve: log-log slope {slope:.4f} (exact -0.5, tol 0.02) -> {'PASS' if ok else 'FAIL'}")
    fixed = np.exp(np.mean(np.log(b[sel, 1] * np.sqrt(b[sel, 0]))))  # prefactor at fixed exponent
    p(f"  plotted prefactor at n=1e12: {fixed:.1f} Ohm.um; Eq.3 formula gives {eq3(1.0):.1f} Ohm.um "
      f"(plotted/formula = {fixed/eq3(1.0):.3f}, i.e. {2.06*fixed/eq3(1.0):.2f} h/4e^2 instead of 2.06)")
    if not ok:
        raise SystemExit("validation failed")

    # ---- cross-check (not counted): Fig.2a four-pair median vs Fig.4 TiAu1
    pairs = ["red", "darkred", "darkblue", "paleblue"]
    grid = np.round(np.arange(1.2, 4.41, 0.2), 1)
    f2 = np.array([np.nanmedian([window_mean(D[("fig2a", c)], g, 0.1) for c in pairs]) for g in grid])
    f4 = np.array([window_mean(D[("fig4", "TiAu1")], g, 0.1) for g in grid])
    p(f"Cross-check: Fig.2a pair-median / Fig.4 TiAu1 at n>=1.8: median {np.median((f2/f4)[grid>=1.8]):.3f}")

    # ---- comparison at model densities in the data range
    tia1, tia2 = D[("fig4", "TiAu1")], D[("fig4", "TiAu2")]
    res = []
    p("")
    p("Lc_um n12 model_dR data_TiAu1 ratio_TiAu1 data_TiAu2 ratio_TiAu2 data/plotted_bound model/Eq3 norm_ratio")
    for lc, arr in sorted(M.items()):
        for n, dr in arr:
            if n < 1.2 - 1e-9 or n > 4.4 + 1e-9:
                continue
            d1 = window_mean(tia1, n)
            d2 = window_mean(tia2, n) if n <= 3.1 + 1e-9 else np.nan
            pb = np.exp(icpt) * n ** slope
            norm = (dr / eq3(n)) / (d1 / pb)
            res.append((lc, n, dr, d1, dr / d1, d2, dr / d2 if d2 == d2 else np.nan, d1 / pb, dr / eq3(n), norm))
            p(f"{lc:5.0f} {n:4.1f} {dr:7.1f} {d1:7.1f} {dr/d1:6.2f} {d2:7.1f} {dr/d2 if d2==d2 else float('nan'):6.2f} "
              f"{d1/pb:6.2f} {dr/eq3(n):6.2f} {norm:6.2f}")
    R = np.array(res)

    p("")
    hit = {}
    for lc in sorted(M):
        r = R[R[:, 0] == lc]
        out = np.sum((r[:, 4] > 2) | (r[:, 4] < 0.5))
        hit[lc] = out == len(r)
        p(f"L_c {lc:g} um: model/TiAu1 = {r[:,4].min():.2f}-{r[:,4].max():.2f} (median {np.median(r[:,4]):.2f}); "
          f"{out}/{len(r)} densities off by >2x; bound-normalised ratio {r[:,9].min():.2f}-{r[:,9].max():.2f}; "
          f"model/TiAu2 {np.nanmin(r[:,6]):.2f}-{np.nanmax(r[:,6]):.2f}")
    # shape: log slope over 2-4
    for lc in sorted(M):
        r = R[(R[:, 0] == lc) & (R[:, 1] >= 2)]
        sm = np.polyfit(np.log(r[:, 1]), np.log(r[:, 2]), 1)[0]
        sd = np.polyfit(np.log(r[:, 1]), np.log(r[:, 3]), 1)[0]
        p(f"Shape n=2-4: log slope model {sm:+.3f} vs TiAu1 data {sd:+.3f} (L_c {lc:g} um)")
    verdict = all(hit.values())
    p("")
    p(f"12-07 KILL RULE (joint claim; off by >2x at every overlapping density, both L_c): {'HIT' if verdict else 'NOT HIT'}")

    with open(os.path.join(HERE, "huard_digitised_compare_results.csv"), "w") as f:
        f.write("# I1 2026-12-09: 12-05 no-refit model dR (per contact) vs digitised Huard 2008 Fig. 4 r = R_odd*w (Ohm.um); "
                "data averaged over +-0.15e12 around each n\n")
        f.write("Lc_um,n_1e12cm2,model_dR,data_TiAu1,model_over_TiAu1,data_TiAu2,model_over_TiAu2,"
                "data_over_plotted_bound,model_over_eq3,bound_normalised_ratio\n")
        for r in R:
            f.write(",".join(f"{v:.4g}" for v in r) + "\n")
    with open(os.path.join(HERE, "huard_digitised_compare_transcript.txt"), "w") as f:
        f.write("\n".join(log) + "\n")

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c in pairs:
        a = D[("fig2a", c)]
        ax[0].plot(a[:, 0], a[:, 1], color="0.75", lw=0.8)
    ax[0].plot(tia1[:, 0], tia1[:, 1], "o-", ms=3, color="tab:orange", label="Huard TiAu1 (Fig. 4)")
    ax[0].plot(tia2[:, 0], tia2[:, 1], "s-", ms=3, color="tab:cyan", label="Huard TiAu2 (Fig. 4)")
    ax[0].plot([], [], color="0.75", label="Huard TiAu1 pairs (Fig. 2a)")
    for lc, ls in ((1.0, "--"), (10.0, "-")):
        a = M[lc]
        ax[0].plot(a[:, 0], a[:, 1], ls, color="k", label=f"model 12-05, L_c={lc:g} um")
    nn = np.linspace(1.0, 8, 100)
    ax[0].plot(nn, eq3(nn), ":", color="tab:red", label="Eq. 3 (2.06 h/4e$^2$)")
    ax[0].plot(nn, np.exp(icpt) * nn ** slope, ":", color="tab:purple", label="Fig. 4 dashed, digitised")
    ax[0].set_xlabel("|n| (10$^{12}$ cm$^{-2}$)"); ax[0].set_ylabel("R$_{odd}$ w  /  model ΔR (Ω·µm)")
    ax[0].set_xlim(1.0, 8); ax[0].set_ylim(0, 750); ax[0].legend(fontsize=7)
    for lc, mk in ((1.0, "s"), (10.0, "o")):
        r = R[R[:, 0] == lc]
        ax[1].plot(r[:, 1], r[:, 4], mk + "-", label=f"model/TiAu1, L_c={lc:g}")
        ax[1].plot(r[:, 1], r[:, 9], mk + ":", label=f"bound-normalised, L_c={lc:g}")
    ax[1].axhspan(0.5, 2, color="tab:green", alpha=0.12, label="within 2x")
    ax[1].set_xlabel("|n| (10$^{12}$ cm$^{-2}$)"); ax[1].set_ylabel("ratio"); ax[1].set_ylim(0, 5)
    ax[1].legend(fontsize=7)
    fig.suptitle("I1 exp 11: 12-05 no-refit Au contact vs digitised Huard 2008 (PRB 78, 121402)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "huard_digitised_compare.png"), dpi=150)


if __name__ == "__main__":
    main()
