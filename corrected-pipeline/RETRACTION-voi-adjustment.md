# EXP-07 — CRITICAL BUG: VOI adjustment retained confounds. Retracts EXP-06 bottom line.
- **Date:** 2026-07-17
- **Severity:** invalidates all prior DCM results (every node set, every run).

## The bug
VOI extraction used `spm.util.voi.adjust = 1`, pointing at an F-contrast built over the **confound** regressors. SPM's `adjust` **retains** the effects the contrast spans (spm_regions.m line 132: "select a contrast over effects to retain") and removes the rest. So we **retained the confounds and removed the mean** — the opposite of denoising.

## Evidence (empirical, decisive)
Correlation of the extracted VOI first-eigenvariate with the confound regressors, sub-10159 (subjects6):
| node | adjust=1 (bug) max\|corr\| | adjust=NaN (fix) max\|corr\| |
|---|---|---|
| MDthal | **0.768** | **0.044** |
| ACC | 0.663 | — |
| Visual | 0.635 | — |

With the bug, the "cleaned" timeseries still carried motion/physiological confounds at r up to 0.77. Every DCM was fit to contaminated signal.

## The fix (verified)
`extract_dcm.m`: `adjust = 1` → **`adjust = NaN`** ("regress out everything" = remove all modeled effects incl. all confounds; keep intrinsic residual). Verified: confound correlation 0.768 → **0.044**.

## Consequences — RETRACTIONS
- **EXP-06 "underpowered ceiling" bottom line is RETRACTED.** The nulls were NOT a data/power limit — they were an artifact of confound-contaminated VOIs.
- The "over-scrubbing / aCompCor" hypothesis was WRONG in direction: we were **under-denoising** (no confounds removed), not over-denoising.
- All prior results are invalid: DMN positive control, thal6, limbic, hipsal, hipins — every LOO and every group PEB.

## What this explains
- First brainstem result = pulsation (confounds fully retained).
- All SZ nulls = weak neural effects buried under retained motion/physio noise.
- Failed hippocampus→insula replication = same cause.

## Next (re-run everything with the fix)
1. Delete contaminated DCMs per set; re-extract with the fixed `adjust=NaN`.
2. Re-run the hippocampus→insula positive control FIRST — decides whether the fix recovers the known effect.
3. Then DMN control, thal6, limbic.
4. Only after clean re-runs is any scientific conclusion valid.

## Reference that caught it
`dcm-spdcm-methodology-reference.md` §0 named VOI adjustment as the #1 likely bug. Confirmed.
