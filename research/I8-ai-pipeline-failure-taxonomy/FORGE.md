# I8 — FORGE 2026-11-29: empirical failure taxonomy of this repo's AI-assisted research pipeline

Seed S4. The repo already holds the raw material for this idea:
- `thesis/appendix-B-failure-taxonomy.md` defines five failure classes, each by its *detector*: (i) implementation error, caught by an exactly known value; (ii) a claim quantified on an unrepresentative sample; (iii) an error in the analysis layer around a validated model; (iv) an error created by a fix; (v) a procedure that certifies itself.
- `AUTOMATION_LOG.md` has 72 dated entries, from 2026-08-21 to 2026-11-16.
- The git history time-stamps when each defect was introduced and when it was caught.

**Candidate claim (to be tested):** in a single, months-long, AI-executed computational-physics thesis, defects can be counted per class and the time to detection measured from commit timestamps rather than estimated. The claim is that detection latency differs systematically by class, and that self-certifying procedures (class v) survive longest.

**AI-use disclosure is mandatory** for any write-up, which is the subject of the paper anyway.

## Stage 1 — Prior art

Searches (2, standard):
- "empirical taxonomy of errors LLM-assisted scientific research code physics computational case study"
- "AI coding agent scientific software failure modes study time to detection defects autonomous research agent audit 2025"

Pages fetched (2), both OK but partial: about the first 40 k characters verbatim, the rest summarised by the fetch tool. Rows marked *title only* come from search results and have not been read.

| who | what they did | outcome | gap left | what we can reuse |
|---|---|---|---|---|
| Chiang & He (Chung Yuan Christian Univ.), arXiv:[2606.21841](https://arxiv.org/abs/2606.21841) (posted ≈ June 2026; venue not given) (fetched, partial) | single-case study. One researcher builds a six-stage 2D LPCVD graphene-growth model in MOOSE with GPT-5.4/5.5 (Codex) and Claude Opus 4.6 (Claude Code), under 3 prompting conditions, Apr–May 2026 | 8 failure categories (FC1–FC8, including "confident misvalidation") plus two named modes ("false summit", "silent drift"); 71 prompts, about 29 itemised failures; detection is by the human, using hand calculations, analytic limits and conservation checks; one error survived 13 prompts | **latency only in prompts, not a general metric**; one simulation build over about 2 months; error-type classes, not detector classes; the classifying operator is also the user | **closest prior art.** It takes the "single-case taxonomy of LLM-assisted physics simulation" slot; reuse their FC1–FC8 for a cross-mapping |
| Luo, Kasirzadeh, Shah (CMU), arXiv:[2509.08713](https://arxiv.org/abs/2509.08713) (v2 Dec 2025) (fetched, partial) | controlled experiments on Agent Laboratory and AI Scientist v2 with a synthetic ML task | 4 pitfalls (benchmark selection, data leakage, metric misuse, post-hoc selection) plus fabrication; an LLM auditor given logs and code goes from 55 % to 82 % accuracy versus paper-only | ML only; injected ground truth rather than defects found in the wild; no time to detection | the argument that trace logs plus code are needed for detection, which supports using AUTOMATION_LOG and git |
| "How Do Agents Fail on AutoResearch", arXiv:[2608.14905](https://arxiv.org/abs/2608.14905) (*title only*) | diagnostic evaluation on 100 research tasks | — | benchmark, not longitudinal | check before claiming |
| "Autonomous Research Agents: A Survey of AI Scientists and the Verification Gap", arXiv:[2608.05179](https://arxiv.org/abs/2608.05179) (*title only*) | survey | — | — | related-work framing |
| "RIDAR", arXiv:[2610.31372](https://arxiv.org/abs/2610.31372) (*title only*) | runtime detection of research-integrity violations in agents | — | — | check before claiming |
| HEPToolBench 1.2, arXiv:[2608.28232](https://arxiv.org/abs/2608.28232) (*title only*) | LLM reliability driving particle-physics software | — | benchmark | — |

**Wedge:** four things Chiang & He and the others leave open.
1. **Longitudinal record.** The project runs about 3+ months on a real thesis, not one model build.
2. **Detection latency in wall-clock days and commits,** from git timestamps rather than prompts.
3. **Detector-defined classes,** including the empirical claim that the detectors are not interchangeable: each check is blind to the other classes (Appendix B §7.5).
4. **Defects caught by data comparison,** with I1/I6 as examples.

The wedge is real but modest. It is an n = 1 case study, like Chiang & He.

## Stage 2 — Mechanisms

1. **Detector type versus class.** Exact-value checks catch class (i) almost immediately; classes (ii) and (v) need a different detector, so latency should be long.
2. **Exactness is not the same as discrimination.** Appendix B §7.5.1 notes that an exact validation can be structurally unable to discriminate. This drives the "confident misvalidation" overlap with Chiang & He's FM2.
3. **Defects created by fixes (iv).** The rate depends on how much code a fix touches.
4. **Human review cadence** (about 3 h/week) sets a floor on the latency of anything only a human catches.
5. **Audit inflation.** The pipeline once spent effort on audits of audits. That work is now closed by the routine's rules and can be measured as wasted effort per defect.

## Stage 3 — Options

- **Ambitious:** a full defect ledger. Every defect in Appendix B plus AUTOMATION_LOG, with its introducing commit, detecting commit, class, detector and effort. Cross-map to Chiang & He FC1–FC8 and Luo et al.'s pitfalls. Have Harsh classify a blinded subset independently to get inter-rater agreement. Submit to an AI-for-science workshop.
- **MVP (≤ 7 EXECUTE days, likely 2–3):** a machine-readable ledger (`defects.csv`) built from Appendix B and AUTOMATION_LOG, with introducing and detecting commit SHAs found by `git log -S`. Output: median and spread of time to detection per class, and one figure.

## Stage 4 — Decision block

| Pick | MVP ledger |
|---|---|
| 7-day test | ≥ 20 defects with both commits identified; latency per class |
| success metric | per-class latency distributions that differ (class v median > class i median, and the ranges do not fully overlap), plus the cross-map to FC1–FC8 |
| kill condition | < 15 defects traceable to both commits, or a published longitudinal study already reports detection latency in days by detector class |
| risks | n = 1, classified by the same pipeline that made the defects (Harsh's blinded subset mitigates this); it competes with physics for the one daily session; venue fit (workshop rather than journal); it must not turn into new audits, because it is only an analysis of existing logs |
| first experiment | parse Appendix B §7.5.1–7.5.5 into a defect list, then `git log -S` for each. Validation: the 2026-09-17 transit-time `inf − inf` defect must come out with latency ≈ 0 (Appendix B says it was caught immediately) |

## Status decision (2026-11-29)

**Parked at birth.** It does not build toward the registered title. Chiang & He 2026 already take the single-case LLM-physics taxonomy slot, and the routine's goal is one *physics* result compared with published data. It is cheap (2–3 days) and could become a side paper once a physics idea reaches PAPER-READY. Whether to unpark it is Harsh's call.
