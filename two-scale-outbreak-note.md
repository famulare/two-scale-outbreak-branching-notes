---
output:
  pdf_document: default
  html_document: default
---
# Outbreak Probability Under Matched Growth Rates:

## Effects of Multiscale Structure and Within-Scale Heterogeneity

**Author:** ChatGPT assistant
**Principal Investigator:** Mike Famulare

---

## 2026-05-28 correction status

This note is retained as an original draft, but its strongest threshold claim is superseded by `critique-2026-05-28.md` and the revised `two-scale-branching.R` script. The corrected script computes exact Reed-Frost household final-size distributions and distinguishes actual branching-process `R` from a homogeneous-reference `R`.

The revised conclusion is narrower: at fixed actual branching-process mean, household structure and household transmissibility heterogeneity can substantially reduce major-outbreak probability relative to a single-scale Poisson benchmark, but they do not create a true zero-survival region for a one-type Galton-Watson process with actual `R > 1`.

---

## 1. Motivation and problem setup

A persistent tension in epidemic modeling is that simple models often predict outbreaks to be much more likely than what we observe in practice. Even when estimated reproduction numbers suggest supercritical dynamics, many introductions fail to establish.

At the same time, there is a well-understood sense in which the *growth rate* of successful outbreaks is often well captured by relatively simple models. Once an epidemic “gets going,” early exponential growth frequently aligns with a single effective reproduction number (R).

This raises a natural and under-examined question:

> **If we match models so that they have the same macroscopic growth rate conditional on an outbreak, how do population structure and heterogeneity affect the probability that an outbreak occurs at all?**

In this note, I look at two sources of structure that are ubiquitous in real populations:

1. **Multiscale transmission structure**, here represented by households embedded in a larger population.
2. **Heterogeneity within a transmission scale**, here represented by variation in household transmissibility.

The key point is that both of these introduce variance *without changing the conditional mean growth rate*. Each additional layer of structure suppresses outbreak probability, even when the epidemic grows at the same rate if it survives. This provides a mechanistic explanation for why outbreaks can be much rarer in the real world than predicted by single-scale homogeneous models.

---

## 2. Modeling framework and relation to prior work

### 2.1 Connection to household epidemic models

The basic setup follows the household epidemic literature, particularly the framework developed by **Ball, Mollison, and Scalia-Tomba (1997)** and related work. As in that literature, we distinguish:

* **within-household transmission**, which is strong but spatially constrained, and
* **between-household transmission**, which is weak but connects the population globally.

The novelty here is not the structure itself, but the explicit focus on **outbreak probability under matched growth rates**, and the systematic addition of heterogeneity within the household scale.

---

### 2.2 Two-scale structure

Each individual has:

* $H$ household contacts (household size $H+1$),
* an expected $K-H$ extra-household contacts under the Poisson global-contact approximation used in the script.

Transmission probabilities:

* $p_h$ for household edges,
* $p_0$ for extra-household edges.

Households are assumed small and fixed; the population is large.

Within a household, transmission follows a **finite Reed–Frost model** on a complete graph. Importantly, household final sizes are computed *exactly*, not approximated by branching processes.

At the population level, early spread between households is approximated by a **Galton–Watson (GW) branching process**, where the branching unit is the household, not the individual. Conditional on household final size $S$, extra-household infections are modeled as Poisson with mean $(K-H)p_0 S$.

---

## 3. Reproduction numbers and growth rates

### 3.1 Individual-level reproduction number

A natural individual-level quantity is the expected number of *direct* transmissions from an infected individual:
$$
R_i = H p_h + (K-H)p_0.
$$

This is useful descriptively, but it is **not** the quantity that governs invasion or long-run growth in a multiscale system. Local transmissions are highly correlated and do not generate independent lineages.

---

### 3.2 Household-level reproduction number (bifurcation parameter)

At the household level, the relevant reproduction number is:
$$
R = (K-H) p_0 \mathbb{E}[S],
$$
where $S$ is the final size of a household epidemic started by a single infected individual.

This $R$:

* is the **mean offspring number** of the household-level GW process,
* determines the invasion threshold ($R>1$),
* determines the **asymptotic growth rate** conditional on outbreak.

Throughout the analysis, $p_0$ is calibrated so that this $R$ takes a prescribed value, ensuring that different models have *matched macroscopic growth rates*.

---

### 3.3 Growth rates conditional on outbreak

Using a discrete-generation convention where one generation corresponds to household-to-household transmission:

* The number of infected households $Z_n$ grows as $Z_n \sim R^n$ conditional on survival.
* The number of infected individuals $I_n$ also grows as $I_n \sim R^n$, up to a multiplicative constant.

The crucial point is that:

* **conditioning on outbreak does not change the exponential growth rate**,
* but it *does* change the composition of the surviving process.

In particular, surviving lineages are **size-biased** toward households with larger $S$, with
$$
\mathbb{E}[S]_{\text{size-biased}} = \frac{\mathbb{E}[S^2]}{\mathbb{E}[S]}.
$$

This explains why outbreaks that do occur often look “more explosive” than the mean parameters suggest, even though the growth rate exponent is unchanged.

---

## 4. Outbreak probability without heterogeneity

### 4.1 Single-scale baseline

As a baseline, consider a homogeneous single-scale model with Poisson offspring:
$$
q = e^{-R(1-q)}.
$$

This model implicitly assumes:

* independent individual transmissions,
* no clustering,
* Poisson offspring with mean $R$.

It is a homogeneous mass-action benchmark, not a global extremal bound. Models with lower offspring variance than Poisson can have higher outbreak probability at the same mean.

---

### 4.2 Two-scale model with finite, homogeneous households

Introducing households while keeping $p_h$ fixed across households changes the offspring distribution at the household level:
$$
q = \mathbb{E}\left[e^{-S (K-H)p_0 (1-q)}\right].
$$

In the corrected numerical comparison, with actual $R$ held fixed:

* outbreak probability is lower than in the single-scale Poisson benchmark,
* the difference is largest near threshold.

This is the first scale-structure effect: clustering shifts mass toward many small failed lineages and a few large successful ones.

(See *Figure 1: Outbreak probability vs $R$* for an example comparison with $K=100$ total contacts, $H=9$ household contacts, 
and $f_hg=30$ such that household edge weights are 30 times extra-household weights.)

![Figure 1: Outbreak probability vs $R$.](figures/outbreak_probability_vs_R.png){width=70%}

---

## 5. Adding heterogeneity within the household scale

### 5.1 Household-level variation in transmissibility

To represent real-world variability in household conditions (crowding, ventilation, behavior), each household is assigned a transmissibility:
$$
p_h \sim \text{Beta}(\alpha,\beta),
$$
rescaled toward a target mean $\mathbb{E}[p_h]$ and then clipped at one.

Within a household, all edges share the same $p_h$; heterogeneity is across households, not within them.

The script recalibrates $p_0$ after this mixture is constructed, so the comparison is matched on actual household-level $R$. When clipping occurs, the realized mean household transmissibility can be slightly below the pre-clipping target.

---

### 5.2 Effect on outbreak probability

With heterogeneous households, the extinction equation becomes:
$$
q = \mathbb{E}_{p_h}\left[\mathbb{E}\left(e^{-S(p_h)(K-H)p_0(1-q)} \mid p_h\right)\right].
$$

In the plotted parameterization, the result is a **second suppression** of outbreak probability:
$$
P_{\text{single}}
>
P_{\text{two-scale}}
>
P_{\text{two-scale + heterogeneity}}.
$$

Crucially, this comparison is made after recalibrating to the same actual household-level $R$.

---

### 5.3 No zero-probability region above the actual threshold

A one-type Galton-Watson process with nonnegative integer offspring and actual mean $R > 1$ has positive survival probability unless the offspring distribution is degenerate at one. Therefore the corrected model does **not** support a region where:
$$
R > 1 \quad \text{but} \quad P(\text{outbreak}) = 0.
$$

The useful interpretation is narrower:

* household clustering and household heterogeneity can strongly suppress outbreak probability near threshold;
* a reproduction number computed under a homogeneous reference model can mislabel the actual branching mean of a heterogeneous model;
* calibration must match the actual offspring mean before interpreting threshold behavior.

The old zero-probability claim is therefore treated as a calibration and final-size-computation artifact, not as a property of the corrected process.

---

## 6. Relative risk and interpretation

To make differences comparable, define the relative risk:
$$
\text{RR}(R) = \frac{P_{\text{model}}(\text{outbreak})}{P_{\text{single}}(\text{outbreak})}.
$$

Results show:

* multiscale structure alone can reduce outbreak probability by 10–30% near threshold,
* adding within-scale heterogeneity can reduce it by much more,
* effects are strongest near $R \downarrow 1$.

(See *Figure 2: Relative risk vs $R$* (same $K=100$, $H=9$, and $f_hg=30$ as before.))

![Figure 2: Relative risk vs $R$.](figures/relative_risk_vs_R.png){width=70%}

---

## 7. Broader interpretation

The key takeaway is not that households are special, but that **real populations are composed of multiple nested scales**, each introducing additional variance:

* individuals within households,
* households within communities,
* communities within regions,
* regions within mobility networks.

Each additional scale:

* preserves the conditional mean growth rate,
* but multiplies variance,
* and therefore suppresses invasion probability.

In this sense, the real world is a *composition of many such variance-inducing layers*. Simple models that collapse these layers into a single effective (R) systematically overestimate outbreak probability.

---

## 8. Summary

* Matching growth rates does **not** imply matching outbreak probabilities.
* Multiscale structure suppresses outbreak probability even when growth is unchanged.
* Heterogeneity within a scale suppresses it further.
* $R$ governs growth conditional on outbreak, not the probability of outbreak.
* This provides a principled explanation for why real epidemics are often rarer than simple models predict.

---

## Technical appendix 

### A. Variables

* $K$: total contacts
* $H$: household contacts
* $p_0$: extra-household transmission probability
* $p_h$: household transmission probability
* $S$: household final size
* $R$: household-level reproduction number

### B. Growth rates

Under discrete household generations:
$$
Z_n \sim R^n, \qquad I_n \sim R^n,
$$
conditional on survival. Conditioning affects composition, not the exponential rate.

### C. Household heterogeneity

To introduce heterogeneity within the household scale while keeping the model tractable, we assume that **household transmission strength varies across households but is homogeneous within each household**. Specifically, each household $i$ draws a transmission weight
$$
p_h^{(i)} \sim \text{Beta}(\alpha,\beta),
$$
and all within-household edges in that household share this value. The distribution is rescaled toward a target mean
$$
\bar p_h = f_{hg} p_0,
$$
then clipped to keep probabilities in $[0,1]$. The realized mean can differ slightly from $\bar p_h$ when clipping occurs, so the script reports clipping diagnostics and recalibrates $p_0$ to match the actual household-level $R$.

This assumption is a modeling convenience rather than a claim about individual-level immunity. Real within-household heterogeneity arises from many mechanisms (behavioral, environmental, immunological), but modeling those directly substantially complicates the state space without altering the qualitative conclusions.

Conditional on $p_h^{(i)}$, household outbreaks follow a finite Reed–Frost model:
$$
S \mid p_h^{(i)} \sim \text{Reed–Frost}(H+1, p_h^{(i)}),
$$
and the household final-size distribution used in the extinction equation is the mixture
$$
P(S = k) = \mathbb{E}_{p_h}\left[P(S = k \mid p_h)\right].
$$

Because the extinction probability depends on the full offspring generating function, added household-scale variation can increase extinction probability at fixed actual $R$ in this model family. The comparison should be read as a calibrated numerical result for this generative model, not as a universal theorem for all offspring distributions with the same mean.

(See *Figure 3: example household edge weight distribution*.)

![Figure 3: example household edge weight distribution.](figures/household_ph_beta_distribution.png){width=70%}
 
## References

1. Ball et al., *Epidemics with two levels of mixing* [(Ann. Appl. Prob.)](https://projecteuclid.org/journals/annals-of-applied-probability/volume-7/issue-1/Epidemics-with-two-levels-of-mixing/10.1214/aoap/1034625252.pdf) :contentReference[oaicite:0]{index=0}

2. Ball et al., *Household epidemic models revisited* [(arXiv)](https://arxiv.org/abs/2505.17890)

3. O’Neill, *Probability of containment for multitype branching processes* [(J. Appl. Prob.)](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/probability-of-containment-for-multitype-branching-process-models-for-emerging-epidemics/439B47B40873FF765F2F34139E7B41CB)

4. Pellis et al., *Seven challenges for metapopulation models* [(Epidemics)](https://www.sciencedirect.com/science/article/pii/S175543651400036X)

5. Ball & Neal, *Poisson approximations for epidemics with two levels of mixing* [(Ann. Prob.)](https://projecteuclid.org/journals/annals-of-probability/volume-32/issue-1B/Poisson-approximations-for-epidemics-with-two-levels-of-mixing/10.1214/aop/1079021475.pdf)

6. Andersson & Britton, *Heterogeneity in epidemic models* [(J. Appl. Prob.)](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/heterogeneity-in-epidemic-models-and-its-effect-on-the-spread-of-infection/61297CB5FD9C86A15E408A5D95CA80F1)

7. Reed–Frost model overview [(Wikipedia)](https://en.wikipedia.org/wiki/Reed%E2%80%93Frost_model) :contentReference[oaicite:1]{index=1}
