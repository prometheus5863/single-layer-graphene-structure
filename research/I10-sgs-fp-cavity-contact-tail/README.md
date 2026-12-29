# I10: Fabry–Pérot cavity length of a ballistic graphene Josephson junction, set by the contact doping tail

Index of this idea's write-ups, oldest first. Status and the kill reason are kept in
[`research/IDEAS.md`](../IDEAS.md); day-by-day notes are in [`research/RESEARCH_LOG.md`](../RESEARCH_LOG.md).

**Status:** killed 2026-12-15 (kill clause 2). The deciding write-up is [`RESULT-2026-12-15.md`](RESULT-2026-12-15.md).

| file | what it covers |
|---|---|
| [`FORGE.md`](FORGE.md) | FORGE 2026-12-13: the contact doping tail sets the density-dependent Fabry–Pérot cavity |
| [`RESULT-2026-12-14.md`](RESULT-2026-12-14.md) | RESULT 2026-12-14: experiment 1, prior-art read and Fourier cavity length vs Calado 2015 |
| [`RESULT-2026-12-15.md`](RESULT-2026-12-15.md) | RESULT 2026-12-15: experiment 2, contact-tail laws vs Ben Shalom 2016 Fig. S3a. Kill clause 2 HIT, I10 KILLED |

The two datasets read different lengths: Calado's is the gate Fourier length dφ/dk_g, Ben Shalom's S3a is the
bias-period length, which equals the pn-to-pn spacing (`RESULT-2026-12-15.md` §2).

[`benshalom2016_figS3a_digitised.csv`](benshalom2016_figS3a_digitised.csv) is also used by
[I11](../I11-sgs-selfconsistent-contact-electrostatics/README.md), which replaced the assumed tail with a solved one.

Scripts (`run_*.py`) and their outputs (`*.csv`, `*.png`, `*.log`) sit next to the write-up that uses them.
