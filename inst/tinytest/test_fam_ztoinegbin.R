source("helper_families.R")

## ---------------------------------------------------------------------------
## Fast pmf-normalization checks for ztoinegbin (regression guard for the
## (1 - omega) double-application bug; see NEWS for development version).
##
## Pre-fix, `R/ztoinegbin.R` redefined `P0 <- (1 - omega) * p_0_base` inside
## `dFun`, `simulate`'s CDF, and `compExpectG1`, and then used the misnamed
## `P0` as if it were `p_0_base` in denominators of the form
## `1 - (1 - omega) * P0`. The truncated pmf thus picked up a spurious extra
## `(1 - omega)` factor in the denominator, breaking eq. (4) of Boehning &
## Friedl (2024, Internat. Statist. Rev.).
##
## These checks are fast (no fitting) and run unconditionally.
## ---------------------------------------------------------------------------

local({
  fam <- ztoinegbin(
    lambdaLink = "log",
    alphaLink  = "log",
    omegaLink  = "logit"
  )

  ## Cover small / medium / large lambda, low / high dispersion, and a
  ## sweep across the inflation weight.
  grid <- expand.grid(
    lambda = c(0.5, 2, 5),
    alpha  = c(0.5, 1.5),
    omega  = c(0.1, 0.5, 0.9)
  )
  eta_all <- cbind(
    fam$links[[1]](grid$lambda),
    fam$links[[2]](grid$alpha),
    fam$links[[3]](grid$omega)
  )

  y_trunc    <- 1:200
  y_nontrunc <- 0:200

  for (i in seq_len(nrow(grid))) {
    eta_i <- eta_all[i, , drop = FALSE]

    pmf_trunc <- vapply(y_trunc, function(y) {
      fam$densityFunction(y, eta_i, type = "trunc")
    }, numeric(1))
    pmf_nontrunc <- vapply(y_nontrunc, function(y) {
      fam$densityFunction(y, eta_i, type = "nontrunc")
    }, numeric(1))

    ## (a) trunc pmf sums to 1
    expect_equal(sum(pmf_trunc), 1, tolerance = 1e-8,
                 info = paste("trunc pmf sum at row", i))
    ## (b) nontrunc pmf sums to 1
    expect_equal(sum(pmf_nontrunc), 1, tolerance = 1e-8,
                 info = paste("nontrunc pmf sum at row", i))

    ## (c) closed-form check at y = 1 — Boehning & Friedl (2024) eq. (4)
    lambda <- grid$lambda[i]
    alpha  <- grid$alpha[i]
    omega  <- grid$omega[i]
    p0 <- dnbinom(0, mu = lambda, size = 1 / alpha)
    p1 <- dnbinom(1, mu = lambda, size = 1 / alpha)
    paper_y1 <- (omega + (1 - omega) * p1) / (1 - (1 - omega) * p0)
    expect_equal(fam$densityFunction(1, eta_i, type = "trunc"),
                 paper_y1, tolerance = 1e-12,
                 info = paste("eq. (4) at y=1, row", i))
  }

  ## (d) consistency between dFun(trunc) and makeMinusLogLike at a few y values.
  i <- which(grid$lambda == 2 & grid$alpha == 1.5 & grid$omega == 0.5)
  eta_i  <- eta_all[i, , drop = FALSE]
  y_vec  <- c(1L, 2L, 3L, 7L)
  Xrow   <- matrix(0, nrow = length(y_vec) * 3L, ncol = 1L)
  offset <- cbind(rep(eta_i[1, 1], length(y_vec)),
                  rep(eta_i[1, 2], length(y_vec)),
                  rep(eta_i[1, 3], length(y_vec)))
  beta <- 0
  per_y_nll <- vapply(seq_along(y_vec), function(k) {
    w <- rep(0, length(y_vec))
    w[k] <- 1
    fam$makeMinusLogLike(y = y_vec, X = Xrow, weight = w,
                         offset = offset, deriv = 0)(beta)
  }, numeric(1))
  dvals <- vapply(y_vec, function(y) {
    fam$densityFunction(y, eta_i, type = "trunc")
  }, numeric(1))
  expect_equal(per_y_nll, -log(dvals), tolerance = 1e-10,
               info = "makeMinusLogLike vs dFun consistency")
})

if (!developer_tests_enabled()) exit_file("developer tests disabled")

inflated_test_data <- load_inflated_test_data()
N <- inflated_test_data$N
x1 <- inflated_test_data$x1
test_inflated <- inflated_test_data$test_inflated

# ztoinegbin
coefficients_ztoinegbin <- c(.6, .2, -1.25, .1, -1, -.3)
#eta <- cbind(coefficients_ztoinegbin[1] + coefficients_ztoinegbin[2] * x1, coefficients_ztoinegbin[3] + coefficients_ztoinegbin[4] * x1, coefficients_ztoinegbin[5] + coefficients_ztoinegbin[6] * x1)

model_ztoinegbin <- ztoinegbin(
  lambdaLink = "log",
  alphaLink  = "log",
  omegaLink  = "logit",
)

#y <- model_ztoinegbin$simulate(n = N, eta = eta, lower = -1)
observed_ztoinegbin <- test_inflated$ztoinegbin1

data_ztoinegbin <- data.frame(
  x = x1[observed_ztoinegbin > 0],
  y = observed_ztoinegbin[observed_ztoinegbin > 0]
)

fit_ztoinegbin <- estimatePopsize(
  formula = y ~ x,
  model   = model_ztoinegbin,
  data    = data_ztoinegbin,
  method = "IRLS",
  controlModel = controlModel(
    omegaFormula = ~ x,
    alphaFormula = ~ x
  ),
  controlMethod = controlMethod(silent = TRUE)
)

expect_silent(summary(fit_ztoinegbin))

expect_silent(print(summary(fit_ztoinegbin)))

# don't change this
expect_true(
  sum(abs(coef(fit_ztoinegbin) - coefficients_ztoinegbin)) < 8
)

expect_silent(
  population_ztoinegbin <- popSizeEst(fit_ztoinegbin)
)

expect_equivalent(
  population_ztoinegbin$pointEstimate,
  N,
  tolerance = .3
)

expect_true(
  (population_ztoinegbin$confidenceInterval[1, 1] < N) &
  (N < population_ztoinegbin$confidenceInterval[1, 2])
)

expect_true(
  (population_ztoinegbin$confidenceInterval[2, 1] < N) &
  (N < population_ztoinegbin$confidenceInterval[2, 2])
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    type = "response",
    se.fit = TRUE
  )[, 4:6] > 0)
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    type = "link",
    se.fit = TRUE
  )[, 4:6]> 0)
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    type = "mean",
    se.fit = TRUE
  )[, c(2, 4)]> 0)
)

expect_equivalent(
  sum(predict(
    fit_ztoinegbin,
    type = "contr"
  )),
  fit_ztoinegbin$populationSize$pointEstimate
)

expect_silent(
  predict(
    fit_ztoinegbin,
    type = "popSize",
    se.fit = TRUE
  )
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    newdata = data.frame(x = x1),
    type = "response",
    se.fit = TRUE
  )[, 4:6] > 0)
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    newdata = data.frame(x = x1),
    type = "link",
    se.fit = TRUE
  )[, 4:6]> 0)
)

expect_true(
  all(predict(
    fit_ztoinegbin,
    newdata = data.frame(x = x1),
    type = "mean",
    se.fit = TRUE
  )[, c(2, 4)]> 0)
)

expect_true(
  sum(predict(
    fit_ztoinegbin,
    newdata = data.frame(x = x1),
    type = "contr"
  )) > N
)

expect_silent(
  predict(
    fit_ztoinegbin,
    newdata = data.frame(x = x1),
    type = "popSize",
    se.fit = TRUE
  )
)
