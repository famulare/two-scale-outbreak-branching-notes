# Project repair plan: matched-kinetics outbreak probability under multiscale structure

Date: 2026-06-04
Status: plan (no code/prose changes made yet)
Author of this plan: Claude (Opus 4.8), with Mike Famulare
Provenance tags used: `[observed]` direct from code/git; `[inferred]` derived here; `[literature]` standard result; `[Mike]` from MF; `[flagged]` my prior / uncertain.

This note supersedes the framing of both `two-scale-outbreak-note.md` (original draft) and `critique-2026-05-28.md` (correction pass). It records (1) an adjudication of the existing dispute, (2) the recovered original intent, and (3) a concrete repair plan. Read `critique-2026-05-28.md` first for the bug-level forensics; this note is the layer above it.

---

## 0. One-paragraph orientation for a future instance

The repo asks: *does multiscale (household) structure change the probability that an introduction establishes, holding "growth" fixed?* The original draft said yes and over-claimed a "R>1 but P=0" region. The critique correctly killed that and fixed two real bugs, but in doing so it matched models on the **household reproduction number R\*** (a per-generation count mean), whereas the original — and scientifically correct — intent was to match on **real-time growth rate r** (what you actually calibrate to from case curves). The repair is to (a) keep the critique's corrections, (b) re-frame the comparison around matched kinetics, and (c) add a real-time (timed) two-level branching model so the matched-`r` comparison can actually be computed, since the current model has no time axis.

---

## 1. Adjudication of the existing dispute

### 1.1 The critique is correct; its forensics verified independently `[observed, git 4022b03]`

Both of the critique's load-bearing factual claims were confirmed against the original committed code, not taken on trust:

- **Bug 1 — wrong household final-size distribution.** Original `household_final_size_probs()` used an inclusion–exclusion formula that for `k=1` collapses to `choose(n-1,0)·(1-p_h)^0 = 1`, i.e. `P(S=1)=1` pre-normalization, *independent of p_h*. Correct value is `(1-p_h)^H`. The current Reed–Frost DP is correct (verified against closed forms for H=1,2 and the embedded `stopifnot` tests).
- **Bug 2 — unmatched calibration.** Original computed `q_two_beta = map_dbl(p0_two, solve_q_two_finite_beta, …)` — the beta curve evaluated at the **homogeneous** `p0_two`, never recalibrated. So the heterogeneous model was compared at the wrong actual mean. The current code fixes this with `solve_p0_for_R_beta`.

### 1.2 What dies, what survives

- **Dies:** "Poisson maximizes outbreak probability / has minimal variance for its mean" (§4.1) — false globally; a sub-Poisson/degenerate offspring has higher survival at the same mean. Also dies: "R>1 but P(outbreak)=0" (§5.3) as a statement about the *actual* offspring mean — impossible for a one-type Galton–Watson process with non-degenerate offspring and mean >1. `[literature]`
- **Survives, rigorously:** the §4.2 "first Jensen effect" — homogeneous households strictly suppress P vs single-scale at matched mean — is correct and provable. `[inferred]` For all models here, offspring = Poisson(λS) mixed; Jensen on the convex map `S ↦ exp(λS(z−1))` gives `G_mix(z) ≥ G_pure(z)` on `[0,1)`, hence higher extinction. The same Jensen argument shows that **within the mixed-Poisson family the paper actually compares, Poisson IS the survival-maximizer** — so §4.1's claim is the right statement with the wrong (universal) quantifier.

### 1.3 New exact result to keep `[inferred, numerically verified]`

Near threshold, the suppression has a closed form. As `R ↓ 1`:
$$\mathrm{RR} \;=\; \frac{P_{\text{structured}}}{P_{\text{single}}} \;\longrightarrow\; \frac{1}{1+\mathrm{CV}_S^2},$$
where `CV_S` is the coefficient of variation of the household final-size distribution (the *mixture* law for the beta model). Derivation: near-critical survival `≈ 2(R−1)/E[N(N−1)]`; for Poisson(λS) offspring `E[N(N−1)] = λ²E[S²]`, and at `R=1`, `λ=1/E[S]`, giving `1+CV_S²`. Verified to 3–4 digits against the script: at `R=1.001`, predicted RR `0.6328` vs actual `0.6330`.

This single result (a) proves the ordering `P_single > P_two > P_{two+β}` (adding beta heterogeneity strictly raises `CV_S²` by the law of total variance), (b) confirms the critique (RR has a positive floor — no zero region at fixed actual R), and (c) quantifies "strongest near threshold." Note the metric ambiguity to fix in prose: *relative* suppression (RR) is most extreme at threshold; *absolute* suppression `P_single − P_two` vanishes at threshold and peaks at intermediate R (≈2 here). The draft conflates the two.

### 1.4 The one-type reduction is exact (justify the critique's assertion) `[inferred]`

The beta-heterogeneous model is genuinely a one-type process for extinction purposes, because each new infected household draws its `p_h` iid from the beta law independent of its parent. Writing `q̄ = E_μ[q]`, the mixture equation `q̄ = Σ_s p_s^{mix} exp(λs(q̄−1))` the code solves is exact, not an approximation. The conclusion "no zero region at fixed actual R" is therefore airtight. **Falsifier / boundary:** this relies on iid offspring types. If household transmissibility were *correlated* across the transmission tree (spatial/SES clustering of `p_h`), it becomes a true multitype process governed by a Perron–Frobenius eigenvalue, and this clean reduction no longer holds (though the threshold result still would).

---

## 2. The recovered original intent (the part that got smoothed away)

`[Mike]` The original exercise was to compare single-level (well-mixed) vs two-level (household) models **at fixed real-time growth rate `r`** — the premise being that calibration learns from kinetics (how cases accumulate and decay), and the claim is that *different substructures with the same kinetics can have different outbreak probabilities*. MF recalls trying to distinguish "R from growth" from a "spectral R" and that this got semantically lost.

### 2.1 Three distinct quantities, one threshold `[literature: Wallinga–Lipsitch 2007; Pellis–Ball–Trapman 2012]`

1. **`r`** — real-time growth rate, `I(t) ∝ e^{rt}`. Observable; timing-weighted.
2. **`R_growth = 1/ĝ(r)`** — the R you'd infer fitting a renewal model with generation-interval (GI) density `g`; `ĝ(r)=∫e^{−rτ}g(τ)dτ`. GI-shape dependent.
3. **`R_*` (spectral)** — dominant eigenvalue of the next-generation operator (household-to-household reproduction number). Pure count object; governs invasion and, with the count PGF, `P`.

All three cross 1 together (so the zero-region stays dead under any matching), but their **magnitudes differ**. The semantic slip was one symbol "R" for all three.

### 2.2 The robust, correct core claim

> **Kinetics do not determine outbreak probability.** `P` is a functional of the offspring-**count** PGF; `(r, GI)` are functionals of the count **and its timing**. They are not in bijection — you can hold `r` (and even the full GI) fixed and still move `P`. Household structure packs a given `r` into a **higher-variance** count distribution (fizzle at S=1 vs rare large burst) → **lower P at matched kinetics.**

This is the calibration-relevant question (you observe `r`/curve shape, not `R_*`) and it is the defensible version of the original thesis.

### 2.3 Where the critique's matched-`R_*` comparison already answers the matched-`r` question `[inferred]`

In the limit of **instantaneous within-household spread** with a shared between-household export profile `w(τ)`:
- single-level: `R_single = 1/ŵ(r)`;
- household: export profile `μ(τ)=E[S]·λ·w(τ)` ⟹ household GI `h=w` ⟹ `R_* = 1/ŵ(r)`.

So `R_* = R_single`: **matched-`r` ⟺ matched-`R`.** The critique's curves and the `1/(1+CV_S²)` law *are* the matched-kinetics answer in this regime — the "matched growth rate" title was correct all along under this (implicit) timing assumption, just never labeled as such. The original point is recoverable inside the corrected numbers.

### 2.4 Where matched-`r` genuinely diverges from matched-`R_*` `[inferred; direction flagged]`

Once within-household transmission has a **non-negligible timescale**, the household export profile `h` is delayed/spread relative to `w` (secondary household cases export later), so `ĥ(r) ≠ ŵ(r)` and `R_* = 1/ĥ(r) ≠ R_growth = 1/ŵ(r)`. Matched-`r` no longer implies matched-`R_*`. This bites hardest in the realistic calibration scenario: fitting a **well-mixed** model to the **observed aggregate** curve, whose GI is the short, bursty within+between mixture. The current generational model has **no time axis**, so it silently sits in the instantaneous case and cannot represent this — *this is the specific thing that was smoothed away.*

**Confidence:** high on the conceptual skeleton and the §2.3 equivalence; **medium/`[flagged]`** on the *direction and magnitude* of the gap in the aggregate-calibration case — calibrating the well-mixed model to the short observed GI partially absorbs the household amplification and could shrink or reshape the gap. Not asserting a sign without computing it.

---

## 3. Repair plan

### Phase A — Re-frame the existing note (prose only, no new model)
Low risk, high clarity. Can be done immediately.

- A1. Replace the §4.1 universal "Poisson maximizes" claim with the **family-local extremal** statement (Poisson maximizes survival within the mixed-Poisson family at matched mean; provable by Jensen).
- A2. Rewrite §5.3 from "R>1 but P=0" to the **misspecification result**: an R estimated under a lower-variance reference model can read >1 while the actual offspring mean is ≤1; the "zero region" lives in *reference*-R, not actual-R. Keep it as a statement about model misspecification, not a threshold violation.
- A3. Add the **`1/(1+CV_S²)` near-threshold law** (§1.3 here) and fix the "strongest near threshold" metric ambiguity (relative vs absolute).
- A4. Add the **`r` / `R_growth` / `R_*` distinction** (§2.1) explicitly, and state the matched-kinetics framing (§2.2) as the governing question.
- A5. Note that the current generational comparison equals the matched-`r` comparison *only* under instantaneous within-household spread (§2.3), flagging it as a scope assumption.
- A6. Preserve provenance: keep `two-scale-outbreak-note.md` correction banner; do not erase the original draft's record.

### Phase B — Build the real-time two-level model (new code)
This is the faithful version of the original exercise. Buildable in ~a day; standard machinery (Pellis–Ball–Trapman Euler–Lotka). `[my proposal]`

- B1. **Within-household:** continuous-time SIR (within-rate `β_h`, recovery `γ`) yielding both final size `S` and the timed infectious-person-time trajectory.
- B2. **Between-household:** each infectious individual exports at rate `β_g`; each export seeds a fresh household. Count `N | trajectory ~ Poisson(β_g · ∫ infectious(t) dt)`.
- B3. **Growth rate** `r` from the household Euler–Lotka `∫ e^{−rt} μ(t) dt = 1`, with `μ(t)=β_g·E[#infectious in household at age t]`.
- B4. **Spectral** `R_* = (β_g/γ)·E[S]` (counts only); **`P`** from the count PGF (timing-independent), same `solve_q_from_pk` machinery as now.
- B5. **Comparison protocol:** calibrate single-level and household models to the **same observed `r` and GI**, then compare `P`. This isolates "same kinetics, different substructure, different invasion probability."
- B6. Recover the current generational result as the `β_h → ∞` (instantaneous) limit — regression check that B reduces to A's numbers.

### Phase C — Quantify the divergence
- C1. Sweep within-household timescale (`β_h/γ`) from instantaneous to slow; plot `P_household / P_single` at matched `r` vs the matched-`R_*` curve. Settles the §2.4 direction question.
- C2. Add the realistic-calibration variant: well-mixed model fit to the aggregate observed GI vs household truth, at matched `r`.

### Phase D — Reconcile downstream knowledge-base claims
Per the critique's "what should change" list, propagate: replace any "R>1 ⟹ possibly zero outbreak" with the misspecification framing; tag every reported R with which of the three quantities it is.

---

## 4. Open questions / falsifiability ledger

- **Q1 (Phase C):** at matched `r` with non-instantaneous within-household spread and aggregate-GI calibration, does household structure suppress `P` more or less than the matched-`R_*` `1/(1+CV_S²)`? **Unresolved; needs B+C.** Falsifier for my expectation: if the well-mixed-fit-to-aggregate-GI gap is *larger* than the matched-`R_*` gap, my "absorption shrinks the gap" prior is wrong.
- **Q2:** does the §1.4 one-type reduction survive correlated household transmissibility? Predicted no (becomes multitype/Perron–Frobenius); threshold result still holds. Build a correlated-type variant to test.
- **Q3:** the `1/(1+CV_S²)` law is asymptotic as `R↓1`; verified converging at `R=1.001`. If it failed to converge there, the derivation is wrong.

## 5. Definition of done

- Note re-framed around matched kinetics with the three-R distinction explicit (Phase A).
- Real-time model exists, reduces to current numbers in the instantaneous limit (Phase B).
- A figure showing `P` vs structure at matched `r` across within-household timescales (Phase C).
- No surviving claim conflates `r`, `R_growth`, and `R_*`.
