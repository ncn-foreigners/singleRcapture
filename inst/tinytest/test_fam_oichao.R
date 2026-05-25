# oichao family tests

oichao_theory_data <- data.frame(
  y = c(rep(2, 95), rep(3, 32))
)

expect_silent(
  fit_oichao_theory <- estimatePopsize(
    formula = y ~ 1,
    model = "oichao",
    data = oichao_theory_data,
    method = "IRLS",
    popVar = "analytic",
    controlMethod = controlMethod(silent = TRUE)
  )
)

expect_equivalent(
  3 * exp(unname(coef(fit_oichao_theory))[1]),
  3 * 32 / 95,
  tolerance = .005
)

expect_equivalent(
  fit_oichao_theory$populationSize$pointEstimate,
  127 + (2 / 9) * 95 ^ 3 / 32 ^ 2,
  tolerance = .005
)

set.seed(2024)
data_oichao_covariate <- data.frame(
  x = rnorm(500)
)
data_oichao_covariate$lambda <- exp(0.2 + 0.35 * data_oichao_covariate$x)
data_oichao_covariate$y <- rpois(
  nrow(data_oichao_covariate),
  data_oichao_covariate$lambda
)
data_oichao_covariate <- subset(data_oichao_covariate, y > 0)

expect_silent(
  fit_oichao_irls <- estimatePopsize(
    formula = y ~ x,
    model = "oichao",
    data = data_oichao_covariate,
    method = "IRLS",
    popVar = "analytic",
    controlMethod = controlMethod(silent = TRUE)
  )
)

expect_silent(
  fit_oichao_optim <- estimatePopsize(
    formula = y ~ x,
    model = oichao(),
    data = data_oichao_covariate,
    method = "optim",
    popVar = "analytic",
    controlMethod = controlMethod(
      silent = TRUE,
      optimMethod = "BFGS",
      maxiter = 500
    )
  )
)

expect_true(
  max(abs(coef(fit_oichao_irls) - coef(fit_oichao_optim))) < 1e-3
)

expect_true(
  abs(
    fit_oichao_irls$populationSize$pointEstimate -
      fit_oichao_optim$populationSize$pointEstimate
  ) < 0.25
)

expect_silent(
  predict(
    fit_oichao_irls,
    type = "response",
    se.fit = TRUE
  )
)

expect_silent(summary(fit_oichao_irls))

expect_silent(popSizeEst(fit_oichao_irls))

set.seed(321)
observed_oichao <- sample(c(1, 2, 3, 4), 20, replace = TRUE)
design_oichao <- cbind(1, rnorm(20))
coefficients_oichao <- c(-0.3, 0.2)
family_oichao <- oichao()
objective_oichao <- family_oichao$makeMinusLogLike(
  y = observed_oichao,
  X = design_oichao,
  weight = rep(1, 20),
  deriv = 0
)
gradient_oichao <- family_oichao$makeMinusLogLike(
  y = observed_oichao,
  X = design_oichao,
  weight = rep(1, 20),
  deriv = 1
)
hessian_oichao <- family_oichao$makeMinusLogLike(
  y = observed_oichao,
  X = design_oichao,
  weight = rep(1, 20),
  deriv = 2
)
eps_fd_oichao <- 1e-6
finite_difference_gradient_oichao <- sapply(1:2, function(j) {
  coefficients_plus <- coefficients_oichao
  coefficients_minus <- coefficients_oichao
  coefficients_plus[j] <- coefficients_plus[j] + eps_fd_oichao
  coefficients_minus[j] <- coefficients_minus[j] - eps_fd_oichao
  (objective_oichao(coefficients_plus) - objective_oichao(coefficients_minus)) /
    (2 * eps_fd_oichao)
})
finite_difference_hessian_oichao <- matrix(0, 2, 2)
for (i in 1:2) {
  for (j in 1:2) {
    ei <- rep(0, 2)
    ej <- rep(0, 2)
    ei[i] <- eps_fd_oichao
    ej[j] <- eps_fd_oichao
    finite_difference_hessian_oichao[i, j] <- (
      objective_oichao(coefficients_oichao + ei + ej) -
        objective_oichao(coefficients_oichao + ei - ej) -
        objective_oichao(coefficients_oichao - ei + ej) +
        objective_oichao(coefficients_oichao - ei - ej)
    ) / (4 * eps_fd_oichao ^ 2)
  }
}

expect_true(
  max(abs(
    as.numeric(-gradient_oichao(coefficients_oichao)) -
      finite_difference_gradient_oichao
  )) < 1e-5
)

expect_true(
  max(abs(
    -hessian_oichao(coefficients_oichao) -
      finite_difference_hessian_oichao
  )) < 1e-3
)

expect_silent(
  fit_oichao <- estimatePopsize(
    formula = y ~ 1,
    data = data.frame(y = c(rep(2, 20), rep(3, 10))),
    model = "oichao",
    controlMethod = controlMethod(silent = TRUE)
  )
)

expect_true(
  all(as.matrix(simulate(fit_oichao, nsim = 4, seed = 1)) %in% 2:3)
)

eta_oichao <- matrix(family_oichao$links[[1]](1.7))

expect_equal(
  as.numeric(family_oichao$mu.eta(eta_oichao, type = "trunc")),
  1.7 / (3 + 1.7),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(family_oichao$mu.eta(eta_oichao, type = "nontrunc")),
  1.7,
  tolerance = 1e-10
)

expect_equal(
  as.numeric(family_oichao$variance(eta_oichao, type = "trunc")),
  (1.7 / (3 + 1.7)) * (3 / (3 + 1.7)),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(family_oichao$densityFunction(2, eta_oichao, type = "trunc")),
  dpois(2, 1.7) / (1 - dpois(0, 1.7)),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(family_oichao$densityFunction(3, eta_oichao, type = "nontrunc")),
  dpois(3, 1.7),
  tolerance = 1e-10
)

oichao_dev_y3 <- as.numeric(family_oichao$devResids(
  y = 3, eta = matrix(family_oichao$links[[1]](100)), wt = 1
))
oichao_dev_y2 <- as.numeric(family_oichao$devResids(
  y = 2, eta = matrix(family_oichao$links[[1]](0.01)), wt = 1
))
expect_true(is.finite(oichao_dev_y3))
expect_true(is.finite(oichao_dev_y2))
expect_true(oichao_dev_y3 > 0)
expect_true(oichao_dev_y2 < 0)
expect_true(abs(oichao_dev_y3) < 1)
expect_true(abs(oichao_dev_y2) < 1)

expect_equal(
  as.numeric(family_oichao$devResids(y = 1, eta = eta_oichao, wt = 1)),
  0,
  tolerance = 1e-10
)
expect_equal(
  as.numeric(family_oichao$devResids(y = 4, eta = eta_oichao, wt = 1)),
  0,
  tolerance = 1e-10
)

expect_silent(
  population_oichao_theory <- popSizeEst(fit_oichao_theory)
)
expect_true(is.finite(population_oichao_theory$variance))
expect_true(population_oichao_theory$variance > 0)
expect_true(
  population_oichao_theory$confidenceInterval[1, "lowerBound"] <=
    population_oichao_theory$pointEstimate
)
expect_true(
  population_oichao_theory$confidenceInterval[1, "upperBound"] >=
    population_oichao_theory$pointEstimate
)

expect_error(oichao(lambdaLink = "log"), pattern = "logthird")

# ---- bias_correction = TRUE tests ----

# Argument validation: bias_correction must be logical length-1 non-NA
expect_error(oichao(bias_correction = "yes"))
expect_error(oichao(bias_correction = NA))
expect_error(oichao(bias_correction = c(TRUE, FALSE)))

# Construct intercept-only data: 95 doubletons, 32 tripletons (n=127)
# eq. 16: num = 95*94*93 = 830910; f0_b = (2/9)*830910/(33*34) ≈ 164.486
# N ≈ 291.486
# eq. 20: V = f0_b^2*(1+(2*95+3*32)^2/((96)*(33)))/(95+32) ≈ 5713.5
oichao_bc_data_std <- data.frame(y = c(rep(2L, 95), rep(3L, 32)))
expect_silent(
  fit_oichao_bc_std <- estimatePopsize(
    formula = y ~ 1,
    model = oichao(bias_correction = TRUE),
    data = oichao_bc_data_std,
    controlMethod = controlMethod(silent = TRUE)
  )
)
num_std <- 95 * 94 * 93
f0b_std <- (2 / 9) * num_std / (33 * 34)
expect_equivalent(
  fit_oichao_bc_std$populationSize$pointEstimate,
  127 + f0b_std,
  tolerance = 1e-5
)

# Variance
pop_oichao_bc_std <- popSizeEst(fit_oichao_bc_std)
V_oichao_std <- f0b_std ^ 2 * (1 + (2 * 95 + 3 * 32) ^ 2 / (96 * 33)) / (95 + 32)
expect_equivalent(
  pop_oichao_bc_std$variance,
  V_oichao_std,
  tolerance = 0.1
)

# contr = TRUE: sum of contributions equals N
oichao_bc_fam <- oichao(bias_correction = TRUE)
eta_oibc <- matrix(
  rep(oichao_bc_fam$links[[1]](1.0), nrow(oichao_bc_data_std)), ncol = 1
)
pw_oibc  <- rep(1, nrow(oichao_bc_data_std))
N_oibc_scalar <- oichao_bc_fam$pointEst(pw_oibc, eta_oibc, contr = FALSE, y = oichao_bc_data_std$y)
contr_oibc     <- oichao_bc_fam$pointEst(pw_oibc, eta_oibc, contr = TRUE,  y = oichao_bc_data_std$y)
expect_equal(sum(contr_oibc), N_oibc_scalar, tolerance = 1e-10)
expect_equal(length(contr_oibc), nrow(oichao_bc_data_std))

# Edge case D: f3 = 0 — denominator (f3+1)(f3+2)=2 keeps result finite
# f2=20, f3=0, n=20 => num=20*19*18=6840; f0_b=(2/9)*6840/2=760 => N=780
oichao_bc_data_f3zero <- data.frame(y = rep(2L, 20))
expect_silent(
  fit_oichao_bc_f3zero <- estimatePopsize(
    formula = y ~ 1,
    model = oichao(bias_correction = TRUE),
    data = oichao_bc_data_f3zero,
    controlMethod = controlMethod(silent = TRUE)
  )
)
expect_equivalent(
  fit_oichao_bc_f3zero$populationSize$pointEstimate,
  780,
  tolerance = 1e-6
)
expect_true(is.finite(fit_oichao_bc_f3zero$populationSize$pointEstimate))
pop_f3zero <- popSizeEst(fit_oichao_bc_f3zero)
expect_true(is.finite(pop_f3zero$variance))
expect_true(pop_f3zero$variance > 0)

# Degenerate case E: f2=2, f3=1 => num=2*1*0=0 => f0_b=0 => N=n=3, no error, no stop
oichao_bc_data_degen <- data.frame(y = c(2L, 2L, 3L))
expect_silent(
  fit_oichao_bc_degen <- estimatePopsize(
    formula = y ~ 1,
    model = oichao(bias_correction = TRUE),
    data = oichao_bc_data_degen,
    controlMethod = controlMethod(silent = TRUE)
  )
)
expect_equivalent(
  fit_oichao_bc_degen$populationSize$pointEstimate,
  3,
  tolerance = 1e-6
)

# Covariate model now SUCCEEDS (calibrated bias-adjusted estimator)
set.seed(42)
oichao_bc_cov_data <- data.frame(
  y = c(rep(2L, 40), rep(3L, 20)),
  x = rnorm(60)
)
expect_silent(
  fit_oichao_bc_cov <- estimatePopsize(
    formula = y ~ x,
    model = oichao(bias_correction = TRUE),
    data = oichao_bc_cov_data,
    controlMethod = controlMethod(silent = TRUE)
  )
)
expect_true(is.finite(fit_oichao_bc_cov$populationSize$pointEstimate))
pop_oichao_bc_cov <- popSizeEst(fit_oichao_bc_cov)
expect_true(is.finite(pop_oichao_bc_cov$variance))
expect_true(pop_oichao_bc_cov$variance > 0)

# Calibration identity: pointEstimate == n + B23 * S (tol 1e-6)
fit_oichao_bc_cov_conv <- estimatePopsize(
  formula = y ~ x,
  model = oichao(bias_correction = FALSE),
  data = oichao_bc_cov_data,
  controlMethod = controlMethod(silent = TRUE)
)
n_oicov  <- nrow(oichao_bc_cov_data)
f2_oicov <- sum(oichao_bc_cov_data$y == 2)
f3_oicov <- sum(oichao_bc_cov_data$y == 3)
B23_oicov <- (f2_oicov - 1) * (f2_oicov - 2) / f2_oicov ^ 2 *
             (f3_oicov ^ 2 / ((f3_oicov + 1) * (f3_oicov + 2)))
S_oicov <- fit_oichao_bc_cov_conv$populationSize$pointEstimate - n_oicov
expect_equivalent(
  fit_oichao_bc_cov$populationSize$pointEstimate,
  n_oicov + B23_oicov * S_oicov,
  tolerance = 1e-6
)

# Homogeneity invariant: when eta is constant (all rows equal), pointEst routes to the
# intercept-only sub-branch and returns the same value as the f-count formula.
oichao_bc_fam2 <- oichao(bias_correction = TRUE)
y_hom_oi  <- c(rep(2L, 95), rep(3L, 32))
pw_hom_oi <- rep(1, 127)
# All eta equal => intercept-only path => same as f-count formula (eq.16)
eta_hom_oi <- matrix(rep(oichao_bc_fam2$links[[1]](1.0), 127), ncol = 1)
N_hom_oi <- oichao_bc_fam2$pointEst(pw_hom_oi, eta_hom_oi, contr = FALSE, y = y_hom_oi)
num_hom  <- 95 * 94 * 93
f0_b_hom_oi <- (2 / 9) * num_hom / (33 * 34)
expect_equal(N_hom_oi, 127 + f0_b_hom_oi, tolerance = 1e-6)

# contr = TRUE in covariate branch: sum of contributions equals N
oichao_bc_cov2_fam <- oichao(bias_correction = TRUE)
eta_oicov2 <- matrix(
  oichao_bc_cov2_fam$links[[1]](
    c(rep(0.8, 40), rep(1.5, 20))
  ),
  ncol = 1
)
pw_oicov2  <- rep(1, 60)
y_oicov2   <- c(rep(2L, 40), rep(3L, 20))
N_oicov2_scalar <- oichao_bc_cov2_fam$pointEst(pw_oicov2, eta_oicov2, contr = FALSE, y = y_oicov2)
contr_oicov2    <- oichao_bc_cov2_fam$pointEst(pw_oicov2, eta_oicov2, contr = TRUE,  y = y_oicov2)
expect_equal(sum(contr_oicov2), N_oicov2_scalar, tolerance = 1e-10)
expect_equal(length(contr_oicov2), 60L)

# Separation: f3==0 in covariate branch => warning, N=n (hidden count 0), finite variance
# Direct family call forces the covariate branch (non-constant eta) with no tripletons.
oichao_bc_sep_fam <- oichao(bias_correction = TRUE)
y_sep_oi   <- c(rep(2L, 20))
pw_sep_oi  <- rep(1, 20)
# Non-constant eta => covariate branch; f3=0 => separation warning
eta_sep_oi <- matrix(oichao_bc_sep_fam$links[[1]](seq(0.5, 2.0, length.out = 20)), ncol = 1)
expect_warning(
  N_sep_oi <- oichao_bc_sep_fam$pointEst(pw_sep_oi, eta_sep_oi, contr = FALSE, y = y_sep_oi),
  pattern = "degenerate or separated"
)
expect_true(is.finite(N_sep_oi))
expect_equal(N_sep_oi, 20, tolerance = 1e-10)

# bias_correction = FALSE (default) is byte-for-byte unchanged:
# result must exactly match oichao() with no argument
oichao_default_fam <- oichao()
oichao_false_fam   <- oichao(bias_correction = FALSE)
eta_oicompat <- matrix(oichao_default_fam$links[[1]](1.7))
pw_oicompat  <- rep(1, 12)
y_oicompat   <- c(2L, 3L, 2L, 3L, 2L, 2L, 3L, 2L, 3L, 2L, 2L, 3L)
expect_equal(
  oichao_default_fam$pointEst(pw_oicompat, matrix(rep(eta_oicompat, 12), ncol = 1), contr = FALSE, y = y_oicompat),
  oichao_false_fam$pointEst(pw_oicompat,   matrix(rep(eta_oicompat, 12), ncol = 1), contr = FALSE, y = y_oicompat)
)
