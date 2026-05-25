# chao family tests

chao_family <- chao()
chao_eta <- matrix(chao_family$links[[1]](1.7))

expect_equal(
  as.numeric(chao_family$mu.eta(chao_eta, type = "trunc")),
  1.7 / (2 + 1.7),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(chao_family$mu.eta(chao_eta, type = "nontrunc")),
  1.7,
  tolerance = 1e-10
)

expect_equal(
  as.numeric(chao_family$variance(chao_eta, type = "trunc")),
  (1.7 / (2 + 1.7)) * (2 / (2 + 1.7)),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(chao_family$densityFunction(1, chao_eta, type = "trunc")),
  dpois(1, 1.7) / (1 - dpois(0, 1.7)),
  tolerance = 1e-10
)

expect_equal(
  as.numeric(chao_family$densityFunction(2, chao_eta, type = "nontrunc")),
  dpois(2, 1.7),
  tolerance = 1e-10
)

chao_dev_y2 <- as.numeric(chao_family$devResids(
  y = 2, eta = matrix(chao_family$links[[1]](100)), wt = 1
))
chao_dev_y1 <- as.numeric(chao_family$devResids(
  y = 1, eta = matrix(chao_family$links[[1]](0.01)), wt = 1
))
expect_true(is.finite(chao_dev_y2))
expect_true(is.finite(chao_dev_y1))
expect_true(chao_dev_y2 > 0)
expect_true(chao_dev_y1 < 0)
expect_true(abs(chao_dev_y2) < 1)
expect_true(abs(chao_dev_y1) < 1)

expect_equal(
  as.numeric(chao_family$devResids(y = 0, eta = chao_eta, wt = 1)),
  0,
  tolerance = 1e-10
)
expect_equal(
  as.numeric(chao_family$devResids(y = 3, eta = chao_eta, wt = 1)),
  0,
  tolerance = 1e-10
)

expect_silent(
  fit_chao <- estimatePopsize(
    formula = TOTAL_SUB ~ .,
    model = chao(),
    data = farmsubmission,
    controlMethod = controlMethod(silent = TRUE)
  )
)

expect_silent(
  predict(
    fit_chao,
    type = "mean"
  )
)

expect_equivalent(
  fit_chao$populationSize$pointEstimate,
  21657,
  tolerance = .005
)

expect_equivalent(
  fit_chao$populationSize$confidenceInterval[1, ],
  list(20883, 22430),
  tolerance = .005
)

expect_silent(
  population_chao <- popSizeEst(fit_chao)
)

expect_true(is.finite(population_chao$variance))
expect_true(population_chao$variance > 0)

# ---- bias_correction = TRUE tests ----

# Argument validation: bias_correction must be logical length-1 non-NA
expect_error(chao(bias_correction = "yes"))
expect_error(chao(bias_correction = NA))
expect_error(chao(bias_correction = c(TRUE, FALSE)))

# Construct intercept-only data: 20 singletons, 10 doubletons (n=30)
# Expected: f0_b = 0.5 * 20 * 19 / (10+1) = 190/11 ≈ 17.2727
# N ≈ 47.2727
# Var = (190/11)^2 * (1 + (20+2*10)^2 / ((21)*(11))) / (20+10) ≈ 78.83
chao_bc_data_std <- data.frame(y = c(rep(1L, 20), rep(2L, 10)))
expect_silent(
  fit_chao_bc_std <- estimatePopsize(
    formula = y ~ 1,
    model = chao(bias_correction = TRUE),
    data = chao_bc_data_std,
    controlMethod = controlMethod(silent = TRUE)
  )
)
expect_equivalent(
  fit_chao_bc_std$populationSize$pointEstimate,
  30 + 0.5 * 20 * 19 / 11,
  tolerance = 1e-6
)

# Variance via popSizeEst
pop_chao_bc_std <- popSizeEst(fit_chao_bc_std)
f0_b_std <- 0.5 * 20 * 19 / 11
V_std <- f0_b_std ^ 2 * (1 + (20 + 2 * 10) ^ 2 / (21 * 11)) / (20 + 10)
expect_equivalent(
  pop_chao_bc_std$variance,
  V_std,
  tolerance = 1e-4
)

# contr = TRUE: sum of contributions equals N
chao_bc_fam <- chao(bias_correction = TRUE)
eta_bc <- matrix(rep(chao_bc_fam$links[[1]](1.5), nrow(chao_bc_data_std)), ncol = 1)
pw_bc  <- rep(1, nrow(chao_bc_data_std))
N_bc_scalar <- chao_bc_fam$pointEst(pw_bc, eta_bc, contr = FALSE, y = chao_bc_data_std$y)
contr_bc     <- chao_bc_fam$pointEst(pw_bc, eta_bc, contr = TRUE,  y = chao_bc_data_std$y)
expect_equal(sum(contr_bc), N_bc_scalar, tolerance = 1e-10)
expect_equal(length(contr_bc), nrow(chao_bc_data_std))

# Edge case B: f2 = 0 — denominator (f2+1)=1 keeps result finite
# f1=15, f2=0, n=15 => f0_b = 0.5*15*14/1 = 105 => N = 120
chao_bc_data_f2zero <- data.frame(y = rep(1L, 15))
expect_silent(
  fit_chao_bc_f2zero <- estimatePopsize(
    formula = y ~ 1,
    model = chao(bias_correction = TRUE),
    data = chao_bc_data_f2zero,
    controlMethod = controlMethod(silent = TRUE)
  )
)
expect_equivalent(
  fit_chao_bc_f2zero$populationSize$pointEstimate,
  120,
  tolerance = 1e-6
)
expect_true(is.finite(fit_chao_bc_f2zero$populationSize$pointEstimate))
pop_f2zero <- popSizeEst(fit_chao_bc_f2zero)
expect_true(is.finite(pop_f2zero$variance))
expect_true(pop_f2zero$variance > 0)
# Cross-check exact variance: f0_b=105, V=105^2*(1+225/16)/15
V_f2zero <- 105 ^ 2 * (1 + 225 / 16) / 15
expect_equivalent(pop_f2zero$variance, V_f2zero, tolerance = 0.5)

# Covariate model must error with "intercept-only" message
set.seed(42)
chao_bc_cov_data <- data.frame(
  y = c(rep(1L, 30), rep(2L, 20)),
  x = rnorm(50)
)
expect_error(
  estimatePopsize(
    formula = y ~ x,
    model = chao(bias_correction = TRUE),
    data = chao_bc_cov_data,
    controlMethod = controlMethod(silent = TRUE)
  ),
  pattern = "intercept-only"
)

# bias_correction = FALSE (default) is byte-for-byte unchanged:
# result must exactly match chao() with no argument
chao_default_fam  <- chao()
chao_false_fam    <- chao(bias_correction = FALSE)
eta_compat <- matrix(chao_default_fam$links[[1]](1.7))
pw_compat  <- rep(1, 10)
y_compat   <- c(1L, 2L, 1L, 2L, 1L, 2L, 1L, 1L, 2L, 1L)
expect_equal(
  chao_default_fam$pointEst(pw_compat, matrix(rep(eta_compat, 10), ncol = 1), contr = FALSE, y = y_compat),
  chao_false_fam$pointEst(pw_compat,   matrix(rep(eta_compat, 10), ncol = 1), contr = FALSE, y = y_compat)
)
