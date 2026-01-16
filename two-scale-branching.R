library(tidyverse)

## ============================================================
## Model parameters
## ============================================================
# K      : total number of contacts per individual
# H      : number of household contacts (household size = H + 1)
# f_hg   : relative infectiousness of a household edge vs a general edge
# R_grid : values of the household-level bifurcation parameter to evaluate

K <- 100.    # total contacts (household + extra-household)
H <- 9       # household contacts
f_hg <- 30   # household edges are f_hg times stronger than global edges

R_grid <- tibble(R = seq(1.05, 3.0, by = 0.05))

## ------------------------------------------------------------
## Household-level heterogeneity in p_h
## ------------------------------------------------------------
# We model household-to-household variability in p_h using a Beta distribution
# with many low-transmission households and a small number of high-risk ones.
# The distribution is rescaled to have the desired mean p_h = f_hg * p0.

alpha_ph <- 0.5
beta_ph  <- 5
n_ph_quad <- 25   # number of quadrature points for mixing over p_h

## ============================================================
## Utility: safe root-finding for extinction probabilities
## ============================================================
# For extinction equations, q = 1 is *always* a valid fixed point.
# uniroot() fails exactly when no interior root exists.
# In that case, extinction probability is 1.

safe_uniroot_01 <- function(f, tol = 1e-12) {
  f0 <- f(0)
  f1 <- f(1 - 1e-12)
  
  # No sign change → only solution is q = 1
  if (f0 * f1 > 0) {
    return(1.0)
  }
  
  uniroot(f, lower = 0, upper = 1 - 1e-12, tol = tol)$root
}

## ============================================================
## Single-scale (homogeneous Poisson) extinction probability
## ============================================================
# q solves: q = exp(-R (1 - q))
# This is the baseline model with no household structure.

solve_q_single <- function(R) {
  f <- function(q) q - exp(-R * (1 - q))
  safe_uniroot_01(f)
}

## ============================================================
## Finite-household Reed–Frost final size distribution
## ============================================================
# Computes P(S = k) for k = 1,...,H+1
# where S is the final size of a Reed–Frost epidemic
# on a complete household of size H + 1 with per-edge p_h.

household_final_size_probs <- function(H, p_h) {
  n <- H + 1
  ks <- 1:n
  
  probs <- map_dbl(ks, function(k) {
    choose(n - 1, k - 1) *
      sum(
        map_dbl(0:(k - 1), function(j) {
          (-1)^j *
            choose(k - 1, j) *
            (1 - p_h)^(j * (n - k + 1))
        })
      )
  })
  
  # Numerical cleanup and normalization
  probs[probs < 0] <- 0
  probs / sum(probs)
}

## ============================================================
## Beta-mixed household final size distribution
## ============================================================
# Each household draws p_h ~ Beta(alpha, beta), rescaled so that
# E[p_h] = p_h_mean. We average the final-size distribution over
# this heterogeneity.

household_final_size_probs_beta <- function(H, p_h_mean,
                                            alpha, beta,
                                            n_quad = 25) {
  
  # Deterministic quadrature via Beta quantiles
  qs <- (seq_len(n_quad) - 0.5) / n_quad
  p_h_vals <- qbeta(qs, alpha, beta)
  
  # Rescale to desired mean
  p_h_vals <- p_h_vals * (p_h_mean / mean(p_h_vals))
  p_h_vals[p_h_vals > 1] <- 1
  
  pk_list <- map(p_h_vals, ~ household_final_size_probs(H, .x))
  pk <- Reduce("+", pk_list) / length(pk_list)
  
  pk / sum(pk)
}

## ============================================================
## Mean household epidemic size
## ============================================================
# These are used to calibrate p0 so that the household-level
# reproduction number equals the target R.

mean_household_size <- function(H, p_h) {
  pk <- household_final_size_probs(H, p_h)
  sum(pk * seq_along(pk))
}

mean_household_size_beta <- function(H, p_h_mean,
                                     alpha, beta,
                                     n_quad = 25) {
  pk <- household_final_size_probs_beta(H, p_h_mean, alpha, beta, n_quad)
  sum(pk * seq_along(pk))
}

## ============================================================
## Two-scale bifurcation parameter
## ============================================================
# R = (K - H) * p0 * E[S]
# where S is the household final size.
# Here we use *homogeneous* p_h to define R.

R_hat_two <- function(p0, K, H) {
  p_h <- f_hg * p0
  mu <- mean_household_size(H, p_h)
  (K - H) * p0 * mu
}

## ============================================================
## Solve for p0 given target R
## ============================================================
# Uses monotonicity of R_hat_two(p0) and Python-style bracketing.

solve_p0_for_R_two <- function(R_target, K, H) {
  
  g <- function(p0) R_hat_two(p0, K, H) - R_target
  
  lower <- 1e-12
  g_lower <- g(lower)
  
  xs <- seq(1e-6, 0.999, length.out = 20000)
  upper <- NA
  
  for (x in xs) {
    gx <- g(x)
    if (g_lower * gx <= 0) {
      upper <- x
      break
    }
  }
  
  if (is.na(upper)) {
    stop("Could not bracket p0 for target R")
  }
  
  uniroot(g, lower = lower, upper = upper, tol = 1e-12)$root
}

## ============================================================
## Two-scale extinction probability (finite households)
## ============================================================
# q solves:
#   q = sum_k P(S = k) * exp(-k * lambda * (1 - q))
# where lambda = (K - H) * p0

solve_q_two_finite <- function(p0, K, H) {
  
  p_h <- f_hg * p0
  lambda <- (K - H) * p0
  
  pk <- household_final_size_probs(H, p_h)
  ks <- seq_along(pk)
  
  f <- function(q) {
    q - sum(pk * exp(-ks * lambda * (1 - q)))
  }
  
  safe_uniroot_01(f)
}

## ============================================================
## Two-scale extinction with heterogeneous households
## ============================================================
solve_q_two_finite_beta <- function(p0, K, H,
                                    alpha, beta,
                                    n_quad = 25) {
  
  p_h_mean <- f_hg * p0
  lambda <- (K - H) * p0
  
  pk <- household_final_size_probs_beta(H, p_h_mean,
                                        alpha, beta, n_quad)
  ks <- seq_along(pk)
  
  f <- function(q) {
    q - sum(pk * exp(-ks * lambda * (1 - q)))
  }
  
  safe_uniroot_01(f)
}

## ============================================================
## Main computation
## ============================================================
results <- R_grid %>%
  mutate(
    # Single-scale baseline
    q_single = map_dbl(R, solve_q_single),
    P_single = 1 - q_single,
    
    # Two-scale calibration
    p0_two = map_dbl(R, solve_p0_for_R_two, K = K, H = H),
    
    # Two-scale outbreak probabilities
    q_two = map_dbl(p0_two, solve_q_two_finite, K = K, H = H),
    P_two = 1 - q_two,
    
    q_two_beta = map_dbl(
      p0_two,
      solve_q_two_finite_beta,
      K = K, H = H,
      alpha = alpha_ph, beta = beta_ph,
      n_quad = n_ph_quad
    ),
    P_two_beta = 1 - q_two_beta
  )

## ============================================================
## Plot 1: Outbreak probability vs R
## ============================================================
plot_data <- results %>%
  select(R, P_single, P_two, P_two_beta) %>%
  pivot_longer(-R, names_to = "model", values_to = "P") %>%
  mutate(
    model = recode(
      model,
      P_single   = "Single-scale (Poisson)",
      P_two      = "Two-scale",
      P_two_beta = "Two-scale + heterogeneous households"
    )
  )

p1 <- ggplot(plot_data, aes(R, P, color = model)) +
  geom_line() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "R (bifurcation & growth rate)",
    y = "P(outbreak)",
    color = "",
    title = "Outbreak probability vs R\nFinite-household two-scale model"
  ) +
  scale_color_discrete(guide = guide_legend(position = "bottom")) +
  theme_bw(base_size = 13)

p1

ggsave("figures/outbreak_probability_vs_R.png", p1,
       width = 7.5, height = 5)

## ============================================================
## Plot 2: Relative risk vs R
## ============================================================
results <- results %>%
  mutate(
    RR_two_vs_single = P_two / P_single,
    RR_two_beta_vs_single = P_two_beta / P_single
  )

rr_plot_data <- results %>%
  select(R, RR_two_vs_single, RR_two_beta_vs_single) %>%
  pivot_longer(-R, names_to = "model", values_to = "RR") %>%
  mutate(
    model = recode(
      model,
      RR_two_vs_single      = "Two-scale",
      RR_two_beta_vs_single = "Two-scale + heterogeneous households"
    )
  )

p2 <- ggplot(rr_plot_data, aes(R, RR, color = model)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
  geom_line() +
  labs(
    x = "R (bifurcation & growth rate)",
    y = "Relative risk of outbreak\n(two-scale / single-scale)",
    color = "",
    title = "Relative risk of outbreak probability"
  ) +
  scale_color_discrete(guide = guide_legend(position = "bottom")) +
  theme_bw(base_size = 13)

p2

ggsave("figures/relative_risk_vs_R.png", p2,
       width = 7.5, height = 5)

## ============================================================
## Plot 3: Example Beta distribution for household p_h
## ============================================================
# Visualize the heterogeneity imposed on households

p0_rep <- results$p0_two[ceiling(nrow(results) / 2)]
p_h_mean <- f_hg * p0_rep

set.seed(1)
p_h_raw <- rbeta(50000, alpha_ph, beta_ph)
p_h_vals <- p_h_raw * (p_h_mean / mean(p_h_raw))
p_h_vals[p_h_vals > 1] <- 1

p3 <- tibble(p_h = p_h_vals) %>%
  ggplot(aes(x = p_h)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 80,
    fill = "#2C7FB8",
    color = "white"
  ) +
  geom_vline(
    xintercept = p_h_mean,
    linetype = "dashed",
    linewidth = 1
  ) +
  labs(
    x = expression(p[h]),
    y = "Density",
    title = expression(
      paste("Household transmission heterogeneity:  ",
            p[h], " ~ Beta(", alpha, ", ", beta, ") (rescaled)")
    ),
    subtitle = paste(
      "Mean p_h =", signif(p_h_mean, 3),
      "| alpha =", alpha_ph,
      "| beta =", beta_ph
    )
  ) +
  theme_bw(base_size = 13)

p3

ggsave("figures/household_ph_beta_distribution.png", p3,
       width = 7.5, height = 5)
