"""I11 experiment 2 sensitivity (2026-12-19): Calado's C_g is read off a twin axis, not printed,
so the one unfixed geometric input is the gate distance d.  Device D (L = 1.0 um), Mo-level
U_c, point and window Fourier lengths for d = 150, 300, 431 (baseline), 700 nm.
Output: calado_dsens.csv (stdout -> run_tf_poisson_calado_dsens.log)."""
import csv, os
import numpy as np
import run_tf_poisson_calado as m

HERE = os.path.dirname(os.path.abspath(__file__))
U_MO = 0.3893
rows = []
for d_nm in (150, 300, 431.1, 700):
    dev = m.LongDevice(1.0 * m.UM, d_nm * m.NM)
    # NB: phi_inf/validation use C_g = 5e10; here only the electrostatics of the box changes,
    # and k_mid is read from the solved sheet, so no C_g enters the observable.
    lp, xp = m.lapp_point(dev, U_MO, 56 * np.pi / (0.8 * m.UM))
    lw, xa, xb = m.lapp_window(dev, U_MO)
    rows.append(dict(d_nm=d_nm, Lapp_point_um=lp / m.UM, Lapp_window_um=lw / m.UM, dev_point_vs_LFP=lp / (0.8 * m.UM) - 1,
                     dev_window_vs_LFP=lw / (0.8 * m.UM) - 1, x_pn_k100_nm=xa / m.NM, x_pn_k217_nm=xb / m.NM))
    print("d = {d_nm:6.1f} nm: L_app point {Lapp_point_um:.4f} um ({dev_point_vs_LFP:+.1%}), window {Lapp_window_um:.4f} um "
          "({dev_window_vs_LFP:+.1%}); x_pn {x_pn_k100_nm:.1f}/{x_pn_k217_nm:.1f} nm".format(**rows[-1]))
with open(os.path.join(HERE, "calado_dsens.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
