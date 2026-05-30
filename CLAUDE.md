# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A small research-note repo exploring one question: **at matched macroscopic growth rate (actual branching-process `R`), how do multi-scale transmission structure and within-scale heterogeneity change the probability that an introduction becomes a major outbreak?** It is analysis + write-up, not a software package.

The core finding (post-correction): at fixed *actual* household-level `R`, household clustering and household-transmissibility heterogeneity suppress major-outbreak probability relative to a single-scale Poisson benchmark — strongest near threshold — but they do **not** create a region of `R > 1` with zero survival probability. `R` governs growth conditional on outbreak, not the probability of outbreak.

## Run

```sh
Rscript two-scale-branching.R
```

Base R only (no packages, no `renv`). Running the script regenerates the three PNGs in `figures/` and prints a summary table + beta-clipping diagnostics to stdout. There is no separate test target — correctness checks are inline `stopifnot()` / residual guards that abort the run if violated (Reed-Frost final-size sanity checks near the top; extinction-root residuals and actual-`R` calibration checks near line ~334–359). If the script completes without error, those checks passed.

To render the note to PDF (note is R Markdown front-matter but plain markdown body):

```sh
Rscript -e 'rmarkdown::render("two-scale-outbreak-note.md")'
```

## Files and their relationship — read this before editing

These four documents are in a specific epistemic relationship. Do not treat them as independent.

- **`two-scale-branching.R`** — the corrected, authoritative computation. Source of truth for all numbers.
- **`critique-2026-05-28.md`** — the audit that found and fixed the original errors. Read this first to understand *why* the code looks the way it does. Key corrections it documents:
  1. The original `household_final_size_probs()` was **not** Reed-Frost — it forced `P(S=1)=1` before normalizing, independent of `p_h`, over-weighting large household outbreaks. Now an exact DP over Reed-Frost generations.
  2. The original heterogeneous-beta curve reused a `p0` calibrated under the homogeneous model, so it was **not** matched on actual `R`. Now `p0` is recalibrated per model (`solve_p0_for_R_*`) so comparisons are at matched actual offspring mean.
  3. "Poisson maximizes outbreak probability at fixed `R`" and "`R>1` but `P=0`" claims were dropped as artifacts.
- **`two-scale-outbreak-note.md`** — original draft, **deliberately retained but superseded**. It carries a `## 2026-05-28 correction status` banner pointing to the critique. Do not silently "fix" it to match the code; its value is partly as the pre-correction record. If asked to revise it, preserve the provenance/correction trail.
- **`two-scale-outbreak-note.pdf`** — rendered note (tracked; may lag the .md).
- **`Ball1997.pdf`** — Ball, Mollison & Scalia-Tomba (1997), the framework reference for two-level-of-mixing household epidemics.

The authorship convention in the note header: ChatGPT assistant as "Author," Mike Famulare as PI. The critique was the correction pass.

## Model architecture (the math the code implements)

Two nested scales, branching unit is the **household**, not the individual:

- **Within household** (size `H+1`): exact finite Reed-Frost final-size distribution `S` via DP over (susceptibles remaining, infectious now) states — `household_final_size_probs()`. Households are homogeneous internally; heterogeneity is *across* households.
- **Between households**: Galton-Watson process. Given household final size `S`, extra-household infections are Poisson with mean `(K-H) p0 S`. Household-level offspring mean is `R = (K-H) p0 E[S]` — this is the bifurcation/threshold parameter and the calibration target.
- **Heterogeneity layer**: `p_h ~ Beta(alpha,beta)` rescaled to a target mean `f_hg * p0` then clipped at 1 (`rescaled_beta_values`). Clipping can pull the realized mean below target, so the script reports clipping diagnostics and recalibrates. Quadrature is deterministic midpoint (`qbeta` at `(i-0.5)/n`) for reproducible output — not random sampling.

**Calibration invariant — preserve this.** Every model curve is compared at *matched actual `R`*. `solve_p0_for_R_*` inverts each model's own `R_hat_*` to hit the target `R_grid` value. The whole point of the critique was that comparing at unmatched actual `R` is the bug. Any new model variant must come with its own `R_hat` and `solve_p0_for_R` so comparisons stay matched. The dashed "homogeneous-reference R" curves in the figures exist specifically to *show* the artifact that arises when you skip recalibration — keep that contrast.

## Naming conventions in the script

- `_single` = single-scale Poisson benchmark; `_two` = two-scale homogeneous households; `_beta` = two-scale + beta-heterogeneous `p_h`.
- `solve_q_*` returns extinction probability `q`; outbreak probability is `1 - q`.
- `_matched` = recalibrated to actual `R`; `_homogeneous_reference` / `_at_homogeneous_p0` = the diagnostic that reuses the homogeneous `p0` (the thing the critique flagged as wrong, kept only to illustrate it).
- `f_hg` = household-edge-to-global-edge transmissibility multiplier (`p_h = f_hg * p0`).
