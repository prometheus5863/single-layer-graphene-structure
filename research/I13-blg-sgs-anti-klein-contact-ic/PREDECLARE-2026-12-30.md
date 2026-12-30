# I13 — contact levels pre-declared 2026-12-30, before any Du 2015 Ch. 4 value is read

Written and committed before the Du thesis (KIT 2015) Ch. 4 supercurrent figures are opened, so the metric (a) level cannot be chosen after seeing the data.

- **Primary level: Ti, W = 4.33 eV**, the value in `src/graphene_contact_doping_model.py` `METAL_WORK_FUNCTIONS["Ti"]`, through the same src W-rule (`contact_edge_carrier_density`, W0 = 5.4 eV) used in I11/I12. Reason: Du's edge contacts are Ti/Al with Ti as the layer touching graphene. Caveat carried from I3: Ti chemisorbs, and src itself flags the W-rule as unreliable for chemisorbed metals.
- **Sensitivity level only: Al, W = 4.28 eV** (polycrystalline Al, Michaelson, J. Appl. Phys. 48, 4729 (1977), [doi:10.1063/1.323539](https://doi.org/10.1063/1.323539)). Al is not in the src table; this level is reported beside Ti and is never used to claim metric (a).
- **Independent check, not a fit:** Du's own n⁰_M = 1.47×10¹² cm⁻² (n-doped metal-overlapped region, thesis §3.3.1) is compared with the derived level once the BLG-DOS profile exists. It is not substituted into the chain for metric (a).
