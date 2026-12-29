# I11: Self-consistent contact electrostatics of a graphene Josephson junction vs measured cavity lengths

Index of this idea's write-ups, oldest first. Status and the kill reason are kept in
[`research/IDEAS.md`](../IDEAS.md); day-by-day notes are in [`research/RESEARCH_LOG.md`](../RESEARCH_LOG.md).

**Status:** killed 2026-12-19 (kill clause 2). The deciding write-up is [`RESULT-2026-12-19.md`](RESULT-2026-12-19.md).

| file | what it covers |
|---|---|
| [`FORGE.md`](FORGE.md) | FORGE 2026-12-16: can a gate-screened Poisson + Thomas–Fermi contact potential reconcile Ben Shalom and Calado? |
| [`RESULT-2026-12-17.md`](RESULT-2026-12-17.md) | RESULT 2026-12-17: experiment 1, Ben Shalom geometry. Fits S3a at RMS 0.050 with the src Nb level and no fitted parameter |
| [`RESULT-2026-12-19.md`](RESULT-2026-12-19.md) | RESULT 2026-12-19: experiment 2, Calado geometry, L_app ≥ L at every contact potential. Kill clause 2 HIT, I11 KILLED |

The 12-17 fit depends on ΔV_g being counted from the device neutrality point. That was still open on 12-17 and
was confirmed from the paper text on 12-19 (`RESULT-2026-12-19.md` §1).

The digitised S3a data come from [I10](../I10-sgs-fp-cavity-contact-tail/README.md). The Ben Shalom contact profile
survives the kill and is the input to [I12](../I12-sgs-supercurrent-pn-asymmetry/FORGE.md).

Scripts (`run_*.py`) and their outputs (`*.csv`, `*.png`, `*.log`) sit next to the write-up that uses them.
