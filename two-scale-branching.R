# Two-scale outbreak branching process
# Household final sizes are computed with an exact Reed-Frost dynamic program.
# This script uses only base R so it runs in a minimal R installation.

# Model parameters
K <- 100                 # total contacts
H <- 9                   # household contacts; household size is H + 1
f_hg <- 30               # household-to-global multiplier: p_h = f_hg * p0

R_grid <- seq(1.05, 3.0, by = 0.05)

# Heterogeneity parameters for p_h
alpha_ph <- 0.5
beta_ph <- 5
n_ph_quad <- 200


# --- Generic branching helpers ---------------------------------------------

lambda_global <- function(p0, K, H) {
  (K - H) * p0
}

solve_q_single <- function(R) {
  if (R <= 1) {
    return(1.0)
  }

  f <- function(q) exp(R * (q - 1)) - q
  uniroot(f, lower = 0, upper = 1 - 1e-12, tol = 1e-12)$root
}

offspring_mean <- function(pk, lambda) {
  lambda * sum(pk * seq_along(pk))
}

solve_q_from_pk <- function(pk, lambda) {
  mean_offspring <- offspring_mean(pk, lambda)

  if (mean_offspring <= 1 + 1e-12) {
    return(1.0)
  }

  f <- function(q) {
    sum(pk * exp(lambda * seq_along(pk) * (q - 1))) - q
  }

  uniroot(f, lower = 0, upper = 1 - 1e-12, tol = 1e-12)$root
}


# --- Reed-Frost household final-size distribution ---------------------------

# Distribution over total cases S = 1, ..., H + 1, starting from one index case.
# Each infectious generation independently infects each still-susceptible
# household member with probability p_h. Infectious periods last one generation.
household_final_size_probs <- function(H, p_h) {
  if (p_h < 0 || p_h > 1) {
    stop("p_h must be in [0, 1]")
  }

  n <- H + 1
  finals <- numeric(n)

  # State is (susceptibles_remaining, infectious_now). Matrix indices are +1.
  current <- matrix(0, nrow = H + 1, ncol = n + 1)
  current[H + 1, 2] <- 1

  for (generation in seq_len(n + 1)) {
    next_state <- matrix(0, nrow = H + 1, ncol = n + 1)

    for (susceptibles in 0:H) {
      for (infectious in 0:n) {
        state_prob <- current[susceptibles + 1, infectious + 1]
        if (state_prob == 0) {
          next
        }

        if (infectious == 0) {
          final_size <- n - susceptibles
          finals[final_size] <- finals[final_size] + state_prob
          next
        }

        infection_prob <- 1 - (1 - p_h)^infectious
        for (new_infections in 0:susceptibles) {
          step_prob <- dbinom(new_infections, susceptibles, infection_prob)

          if (new_infections == 0) {
            final_size <- n - susceptibles
            finals[final_size] <- finals[final_size] + state_prob * step_prob
          } else {
            next_state[
              susceptibles - new_infections + 1,
              new_infections + 1
            ] <- next_state[
              susceptibles - new_infections + 1,
              new_infections + 1
            ] + state_prob * step_prob
          }
        }
      }
    }

    current <- next_state
    if (sum(current) < 1e-14) {
      break
    }
  }

  finals / sum(finals)
}

stopifnot(abs(sum(household_final_size_probs(H, 0)) - 1) < 1e-12)
stopifnot(abs(household_final_size_probs(H, 0)[1] - 1) < 1e-12)
stopifnot(max(abs(household_final_size_probs(1, 0.25) - c(0.75, 0.25))) < 1e-12)

p_test <- 0.25
expected_H2 <- c((1 - p_test)^2, 2 * p_test * (1 - p_test)^2, p_test^2 * (3 - 2 * p_test))
stopifnot(max(abs(household_final_size_probs(2, p_test) - expected_H2)) < 1e-12)


# --- Household heterogeneity ------------------------------------------------

rescaled_beta_raw_values <- function(p_h_mean, alpha, beta, n = n_ph_quad) {
  # Deterministic midpoint quadrature gives stable script output.
  x <- qbeta((seq_len(n) - 0.5) / n, alpha, beta)
  x * (p_h_mean / mean(x))
}

rescaled_beta_values <- function(p_h_mean, alpha, beta, n = n_ph_quad) {
  pmin(rescaled_beta_raw_values(p_h_mean, alpha, beta, n), 1)
}

beta_clipping_stats <- function(p_h_mean, alpha, beta, n = n_ph_quad) {
  raw_values <- rescaled_beta_raw_values(p_h_mean, alpha, beta, n)
  clipped_values <- pmin(raw_values, 1)
  c(
    target_p_h_mean = p_h_mean,
    effective_p_h_mean = mean(clipped_values),
    clipped_mass = mean(raw_values > 1)
  )
}

household_final_size_probs_beta <- function(
  H,
  p_h_mean,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
) {
  p_h_values <- rescaled_beta_values(p_h_mean, alpha, beta, n_quad)
  pk_mat <- vapply(
    p_h_values,
    function(p_h) household_final_size_probs(H, p_h),
    numeric(H + 1)
  )

  rowMeans(pk_mat)
}


# --- Reproduction-number calibration ---------------------------------------

mean_household_size <- function(H, p_h) {
  pk <- household_final_size_probs(H, p_h)
  sum(pk * seq_along(pk))
}

mean_household_size_beta <- function(
  H,
  p_h_mean,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
) {
  pk <- household_final_size_probs_beta(H, p_h_mean, alpha, beta, n_quad)
  sum(pk * seq_along(pk))
}

R_hat_two <- function(p0, K, H) {
  lambda <- lambda_global(p0, K, H)
  p_h <- f_hg * p0
  lambda * mean_household_size(H, p_h)
}

R_hat_two_beta <- function(
  p0,
  K,
  H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
) {
  lambda <- lambda_global(p0, K, H)
  p_h_mean <- f_hg * p0
  lambda * mean_household_size_beta(H, p_h_mean, alpha, beta, n_quad)
}

solve_p0_for_R <- function(R_target, R_fun) {
  upper <- min(0.999 / f_hg, 0.999)
  f <- function(p0) R_fun(p0) - R_target

  if (f(upper) < 0) {
    stop("R_target is not reachable before p_h reaches one")
  }

  uniroot(f, lower = 0, upper = upper, tol = 1e-12)$root
}

solve_p0_for_R_two <- function(R_target, K, H) {
  solve_p0_for_R(
    R_target,
    function(p0) R_hat_two(p0, K, H)
  )
}

solve_p0_for_R_beta <- function(
  R_target,
  K,
  H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
) {
  solve_p0_for_R(
    R_target,
    function(p0) R_hat_two_beta(p0, K, H, alpha, beta, n_quad)
  )
}


# --- Extinction probabilities ----------------------------------------------

solve_q_two_finite <- function(p0, K, H) {
  lambda <- lambda_global(p0, K, H)
  p_h <- f_hg * p0
  pk <- household_final_size_probs(H, p_h)
  solve_q_from_pk(pk, lambda)
}

solve_q_two_finite_beta <- function(
  p0,
  K,
  H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
) {
  lambda <- lambda_global(p0, K, H)
  p_h_mean <- f_hg * p0
  pk <- household_final_size_probs_beta(H, p_h_mean, alpha, beta, n_quad)
  solve_q_from_pk(pk, lambda)
}


# --- Compute model curves ---------------------------------------------------

P_single <- vapply(R_grid, function(R) 1 - solve_q_single(R), numeric(1))

p0_two <- vapply(R_grid, solve_p0_for_R_two, numeric(1), K = K, H = H)
P_two <- vapply(p0_two, function(p0) 1 - solve_q_two_finite(p0, K, H), numeric(1))
R_two_check <- vapply(p0_two, R_hat_two, numeric(1), K = K, H = H)

p0_beta_matched <- vapply(
  R_grid,
  solve_p0_for_R_beta,
  numeric(1),
  K = K,
  H = H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
)
P_two_beta_matched <- vapply(
  p0_beta_matched,
  function(p0) 1 - solve_q_two_finite_beta(p0, K, H, alpha_ph, beta_ph, n_ph_quad),
  numeric(1)
)
R_beta_check <- vapply(
  p0_beta_matched,
  R_hat_two_beta,
  numeric(1),
  K = K,
  H = H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
)

# Diagnostic: what happens if beta heterogeneity is evaluated at the
# homogeneous-household p0 instead of recalibrating to its actual R?
R_beta_at_homogeneous_p0 <- vapply(
  p0_two,
  R_hat_two_beta,
  numeric(1),
  K = K,
  H = H,
  alpha = alpha_ph,
  beta = beta_ph,
  n_quad = n_ph_quad
)
P_two_beta_homogeneous_reference <- vapply(
  p0_two,
  function(p0) 1 - solve_q_two_finite_beta(p0, K, H, alpha_ph, beta_ph, n_ph_quad),
  numeric(1)
)

beta_clipping <- t(vapply(
  f_hg * p0_beta_matched,
  beta_clipping_stats,
  numeric(3),
  alpha = alpha_ph,
  beta = beta_ph,
  n = n_ph_quad
))

results <- data.frame(
  R = R_grid,
  P_single = P_single,
  p0_two = p0_two,
  P_two = P_two,
  R_two_check = R_two_check,
  p0_beta_matched = p0_beta_matched,
  P_two_beta_matched = P_two_beta_matched,
  R_beta_check = R_beta_check,
  beta_target_p_h_mean = beta_clipping[, "target_p_h_mean"],
  beta_effective_p_h_mean = beta_clipping[, "effective_p_h_mean"],
  beta_clipped_mass = beta_clipping[, "clipped_mass"],
  R_beta_at_homogeneous_p0 = R_beta_at_homogeneous_p0,
  P_two_beta_homogeneous_reference = P_two_beta_homogeneous_reference
)

single_root_residual <- max(abs(exp(R_grid * ((1 - P_single) - 1)) - (1 - P_single)))
if (single_root_residual > 1e-8) {
  stop("Single-scale extinction root residual exceeds tolerance")
}

two_root_residual <- vapply(seq_along(R_grid), function(i) {
  q <- 1 - P_two[i]
  pk <- household_final_size_probs(H, f_hg * p0_two[i])
  lambda <- lambda_global(p0_two[i], K, H)
  abs(sum(pk * exp(lambda * seq_along(pk) * (q - 1))) - q)
}, numeric(1))

beta_root_residual <- vapply(seq_along(R_grid), function(i) {
  q <- 1 - P_two_beta_matched[i]
  pk <- household_final_size_probs_beta(H, f_hg * p0_beta_matched[i], alpha_ph, beta_ph, n_ph_quad)
  lambda <- lambda_global(p0_beta_matched[i], K, H)
  abs(sum(pk * exp(lambda * seq_along(pk) * (q - 1))) - q)
}, numeric(1))

if (max(abs(R_two_check - R_grid)) > 1e-7 || max(abs(R_beta_check - R_grid)) > 1e-7) {
  stop("Actual-R calibration check exceeds tolerance")
}

if (max(two_root_residual) > 1e-8 || max(beta_root_residual) > 1e-8) {
  stop("Two-scale extinction root residual exceeds tolerance")
}


# --- Plot helpers -----------------------------------------------------------

open_png <- function(filename, width = 8, height = 5) {
  png(filename, width = width, height = height, units = "in", res = 300)
  par(mar = c(4.8, 5.0, 4.0, 1.2), las = 1, xaxs = "i", yaxs = "i")
}

colors <- c(
  single = "#111111",
  household = "#2a6fbb",
  beta = "#bf4e30"
)


# --- Figure 1: outbreak probability ----------------------------------------

open_png("figures/outbreak_probability_vs_R.png", width = 8, height = 5)
plot(
  results$R,
  results$P_single,
  type = "l",
  lwd = 2,
  col = colors["single"],
  ylim = c(0, 1),
  xlab = "R",
  ylab = "Probability of major outbreak",
  main = "Outbreak probability under one- and two-scale branching models"
)
lines(results$R, results$P_two, lwd = 2, col = colors["household"])
lines(results$R, results$P_two_beta_matched, lwd = 2, col = colors["beta"])
lines(results$R, results$P_two_beta_homogeneous_reference, lwd = 2, col = colors["beta"], lty = 2)
mtext(
  sprintf("K = %s, H = %s, p_h = %s p0; beta alpha = %s, beta = %s", K, H, f_hg, alpha_ph, beta_ph),
  side = 3,
  line = 0.5,
  cex = 0.8
)
legend(
  "bottomright",
  legend = c(
    "Single-scale Poisson",
    "Two-scale households, actual R matched",
    "Two-scale + beta p_h, actual R matched",
    "Two-scale + beta p_h, homogeneous-reference R"
  ),
  col = c(colors["single"], colors["household"], colors["beta"], colors["beta"]),
  lty = c(1, 1, 1, 2),
  lwd = 2,
  bty = "n",
  cex = 0.8
)
invisible(dev.off())


# --- Figure 2: relative outbreak probability --------------------------------

open_png("figures/relative_risk_vs_R.png", width = 8, height = 5)
plot(
  results$R,
  results$P_two / results$P_single,
  type = "l",
  lwd = 2,
  col = colors["household"],
  ylim = c(0, 1.05),
  xlab = "R",
  ylab = "Outbreak probability / single-scale Poisson probability",
  main = "Structured models can reduce outbreak probability at matched actual R"
)
abline(h = 1, lty = 3, col = "gray50")
lines(results$R, results$P_two_beta_matched / results$P_single, lwd = 2, col = colors["beta"])
lines(results$R, results$P_two_beta_homogeneous_reference / results$P_single, lwd = 2, col = colors["beta"], lty = 2)
mtext(
  "Dashed curve isolates homogeneous-reference calibration from actual-R matching.",
  side = 3,
  line = 0.5,
  cex = 0.8
)
legend(
  "bottomright",
  legend = c(
    "Two-scale households, actual R matched",
    "Two-scale + beta p_h, actual R matched",
    "Two-scale + beta p_h, homogeneous-reference R"
  ),
  col = c(colors["household"], colors["beta"], colors["beta"]),
  lty = c(1, 1, 2),
  lwd = 2,
  bty = "n",
  cex = 0.8
)
invisible(dev.off())


# --- Figure 3: beta distribution of p_h -------------------------------------

rep_R <- 2.0
rep_p0 <- solve_p0_for_R_beta(rep_R, K, H, alpha_ph, beta_ph, n_ph_quad)
rep_p_h_mean <- f_hg * rep_p0
p_h_vals <- rescaled_beta_values(rep_p_h_mean, alpha_ph, beta_ph, n = 50000)
rep_p_h_effective_mean <- mean(p_h_vals)

open_png("figures/household_ph_beta_distribution.png", width = 7, height = 4.5)
hist(
  p_h_vals,
  breaks = 80,
  col = "#4c78a8",
  border = "white",
  main = "Beta-distributed household transmissibility",
  xlab = "p_h",
  ylab = "Count"
)
abline(v = rep_p_h_mean, col = "#bf4e30", lwd = 2)
abline(v = rep_p_h_effective_mean, col = "#111111", lwd = 2, lty = 2)
mtext(
  sprintf("Representative matched R = %.1f; red = target mean, dashed = effective mean after clipping", rep_R),
  side = 3,
  line = 0.5,
  cex = 0.8
)
legend(
  "topright",
  legend = c("Target mean before clipping", "Effective mean after clipping"),
  col = c("#bf4e30", "#111111"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n",
  cex = 0.8
)
invisible(dev.off())


# --- Console summary ---------------------------------------------------------

summary_R <- c(1.05, 1.10, 1.20, 1.50, 2.00, 3.00)
summary_keep <- vapply(
  results$R,
  function(R) any(abs(R - summary_R) < 1e-9),
  logical(1)
)

summary_table <- results[summary_keep, c(
  "R",
  "P_single",
  "P_two",
  "P_two_beta_matched",
  "R_beta_at_homogeneous_p0",
  "P_two_beta_homogeneous_reference"
)]

print(summary_table, row.names = FALSE, digits = 4)

clipping_table <- results[summary_keep, c(
  "R",
  "beta_target_p_h_mean",
  "beta_effective_p_h_mean",
  "beta_clipped_mass"
)]

cat("\nBeta p_h clipping diagnostics for actual-R-matched curve:\n")
print(clipping_table, row.names = FALSE, digits = 4)

cat("\nFigures written:\n")
cat("  figures/outbreak_probability_vs_R.png\n")
cat("  figures/relative_risk_vs_R.png\n")
cat("  figures/household_ph_beta_distribution.png\n")
