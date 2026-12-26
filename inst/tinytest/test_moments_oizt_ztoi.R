# Closed-form first and second moments for OIZT and ZTOI families from
# Boehning & Friedl (2024), Appendix B (<doi:10.1111/insr.12570>).
# Paper notation: w := w_+ (OIZT) or w_1 (ZTOI); package omega = 1 - w.
# Geometric base in paper has p(y | theta) = theta * (1 - theta)^y,
# so package lambda = (1 - theta) / theta.
# Poisson base has theta = lambda.

check_trunc_moments <- function(family, lambda, omega, e1, e2, label) {
  eta <- cbind(
    family$links[[1]](lambda),
    family$links[[2]](omega)
  )

  expect_equal(
    as.numeric(family$mu.eta(eta, type = "trunc")),
    e1,
    tolerance = 1e-10,
    info = paste(label, "truncated mean")
  )

  expect_equal(
    as.numeric(family$variance(eta, type = "trunc")),
    e2 - e1 ^ 2,
    tolerance = 1e-10,
    info = paste(label, "truncated variance")
  )
}

w_grid <- c(0.15, 0.45, 0.75, 0.90)
theta_geom_grid <- c(0.2, 0.5, 0.8)
theta_pois_grid <- c(0.3, 1.2, 3.5)

geom_grid <- expand.grid(w = w_grid, theta = theta_geom_grid)
pois_grid <- expand.grid(w = w_grid, theta = theta_pois_grid)

# OIZT, geometric base
local({
  w <- geom_grid$w
  theta <- geom_grid$theta
  e1 <- 1 - w + w / theta
  e2 <- 1 - w + (w / theta ^ 2) * (2 - theta)
  check_trunc_moments(
    family = oiztgeom(),
    lambda = (1 - theta) / theta,
    omega = 1 - w,
    e1 = e1,
    e2 = e2,
    label = "oiztgeom"
  )
})

# OIZT, Poisson base
local({
  w <- pois_grid$w
  theta <- pois_grid$theta
  denom <- 1 - exp(-theta)
  e1 <- 1 - w + w * theta / denom
  e2 <- 1 - w + (w / denom) * theta * (1 + theta)
  check_trunc_moments(
    family = oiztpoisson(),
    lambda = theta,
    omega = 1 - w,
    e1 = e1,
    e2 = e2,
    label = "oiztpoisson"
  )
})

# ZTOI, geometric base
local({
  w <- geom_grid$w
  theta <- geom_grid$theta
  denom <- 1 - w * theta
  e1 <- (1 - w) / denom + (w / denom) * (1 - theta) / theta
  e2 <- (1 - w) / denom + (w / denom) * (1 / theta ^ 2) * (1 - theta) * (2 - theta)
  check_trunc_moments(
    family = ztoigeom(),
    lambda = (1 - theta) / theta,
    omega = 1 - w,
    e1 = e1,
    e2 = e2,
    label = "ztoigeom"
  )
})

# ZTOI, Poisson base
local({
  w <- pois_grid$w
  theta <- pois_grid$theta
  denom <- 1 - w * exp(-theta)
  e1 <- (1 - w) / denom + (w * theta) / denom
  e2 <- (1 - w) / denom + (w / denom) * theta * (1 + theta)
  check_trunc_moments(
    family = ztoipoisson(),
    lambda = theta,
    omega = 1 - w,
    e1 = e1,
    e2 = e2,
    label = "ztoipoisson"
  )
})
