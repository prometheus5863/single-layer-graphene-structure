# I6: Ballistic vs diffusive transport across the metal-doped contact junction

Index of this idea's write-ups, oldest first. Status is kept in
[`research/IDEAS.md`](../IDEAS.md); day-by-day notes are in [`research/RESEARCH_LOG.md`](../RESEARCH_LOG.md).

**Status:** parked 2026-12-01 and folded into [I1](../I1-tlm-on-doping-profile/README.md) as its junction-term
robustness check. No kill condition was hit. The deciding write-up is [`RESULT-2026-12-01.md`](RESULT-2026-12-01.md).

| file | what it covers |
|---|---|
| [`FORGE.md`](FORGE.md) | FORGE 2026-11-22: ballistic (Landauer) transport across the contact junction vs the repo's diffusive R_extra |
| [`RESULT-2026-11-26.md`](RESULT-2026-11-26.md) | experiment 1: ballistic junction resistance on the gate-tuned Au edge |
| [`RESULT-2026-11-27.md`](RESULT-2026-11-27.md) | experiment 2: full ambipolar R_c(V_g) with one fitted parameter |
| [`RESULT-2026-11-28.md`](RESULT-2026-11-28.md) | experiment 3: diffusive vs ballistic head to head; Passi and Malec disagree |
| [`RESULT-2026-11-30.md`](RESULT-2026-11-30.md) | experiment 4: full Malec 2011 Fig. 3B curve as the tie-breaker |
| [`RESULT-2026-12-01.md`](RESULT-2026-12-01.md) | experiment 5: the same curve with the gap-channel neutrality point at +85 V |

**Read the Malec numbers of 11-27, 11-28 and 11-30 with care.** They assume the channel is neutral at V_g = 0. The
11-30 write-up found that this is wrong for that device, and 12-01 redoes the Fig. 3B comparison with the corrected zero.

Scripts (`run_*.py`) and their outputs (`*.csv`, `*.png`, `*_transcript.txt`) sit next to the write-up that uses them.
