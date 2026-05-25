#' @rdname singleRmodels
#' @importFrom stats dbinom
#' @export
chao <- function(lambdaLink = "loghalf",
                 bias_correction = FALSE,
                 ...) {
  if (missing(lambdaLink)) lambdaLink <- "loghalf"
  stopifnot(is.logical(bias_correction), length(bias_correction) == 1, !is.na(bias_correction))
  
  links <- list()
  attr(links, "linkNames") <- c(lambdaLink)
  
  lambdaLink <- switch (lambdaLink,
    "loghalf" = singleRinternalloghalfLink
  )
  
  links[1] <- c(lambdaLink)
  
  mu.eta <- function(eta, type = "trunc", deriv = FALSE, ...) {
    lambda <- lambdaLink(eta, inverse = TRUE)
    
    if (!deriv) {
      switch (type,
        "nontrunc" = lambda,
        "trunc" = (lambda / 2) / (1 + lambda / 2)
      )
    } else {
      switch (type,
        "nontrunc" = cbind(1 * lambdaLink(eta, inverse = TRUE, deriv = 1)),
        "trunc" = cbind(
          (2 / (lambda + 2) ^ 2) *
            lambdaLink(eta, inverse = TRUE, deriv = 1)
        )
      )
    }
  }
  
  variance <- function(eta, type = "nontrunc", ...) {
    lambda <- lambdaLink(eta, inverse = TRUE)
    switch (type,
    "nontrunc" = lambda,
    "trunc" = ((lambda / 2) / (1 + lambda / 2)) * (1 / (1 + lambda / 2))
    )
  }
  
  Wfun <- function(prior, eta, y, ...) {
    iddx <- y %in% 1:2
    lambda <- lambdaLink(eta, inverse = TRUE)[iddx]
    z <- (lambda / 2) / (1 + lambda / 2)
    res <- iddx
    res[iddx] <- -prior[iddx] * (
      -2 / (lambda * (2 + lambda) ^ 2) *
        lambdaLink(eta, inverse = TRUE, deriv = 1)[iddx] ^ 2)
    
    matrix(res, ncol = 1, 
           dimnames = list(rownames(eta), 
                           c("lambda")))
  }
  
  funcZ <- function(eta, weight, y, prior, ...) {
    iddx <- y %in% 1:2
    z <- y - 1
    lambda <- lambdaLink(eta, inverse = TRUE)[iddx]
    
    res <- iddx
    res[iddx] <- prior[iddx] * (((z[iddx] - 1) * lambda + 2 * z[iddx]) / 
    (lambda * (2 + lambda))) * lambdaLink(eta, inverse = TRUE, deriv = 1)[iddx] / weight[iddx, ]
    res
  }

  minusLogLike <- function(y, X, 
                           weight = 1, 
                           NbyK = FALSE, 
                           vectorDer = FALSE, 
                           deriv = 0,
                           offset,
                           eta, 
                           ...) {
    y <- as.numeric(y)
    z <- y - 1
    if (is.null(weight)) {
      weight <- 1
    }
    
    iddx <- y %in% 1:2
    if (missing(offset)) {
      offset <- cbind(rep(0, NROW(X)))
    }
    
    if (!(deriv %in% c(0, 1, 2))) 
      stop("Only score function and derivatives up to 2 are supported.")
    
    # to make it conform to how switch in R works, i.e. indexing begins with 1
    deriv <- deriv + 1
    
    switch (deriv,
      function(beta, eta) {
        if (missing(eta)) {
          eta <- as.matrix(X) %*% beta + offset
        }
        lambda <- lambdaLink(eta, inverse = TRUE)[iddx]
        -sum(weight[iddx] * dbinom(size = 1, 
                                   prob = ((lambda / 2) / (1 + lambda / 2)),
                                   log  = TRUE,
                                   x    = z[iddx]))
      },
      function(beta) {
        eta <- as.matrix(X) %*% beta + offset
        lambda <- lambdaLink(eta, inverse = TRUE)[iddx]
        G0 <- iddx
        G0[iddx] <- ((z[iddx] - 1) * lambda + 2 * z[iddx]) / 
          (lambda * (2 + lambda)) * weight[iddx] * 
          lambdaLink(eta, inverse = TRUE, deriv = 1)[iddx]
        
        if (NbyK) {
          return(as.data.frame(X[iddx, , drop = FALSE]) * G0)
        }
        if (vectorDer) {
          return(matrix(G0, ncol = 1))
        }
        
        t(X) %*% G0
      },
      function(beta) {
        eta <- as.matrix(X) %*% beta + offset
        lambda <- lambdaLink(eta, inverse = TRUE)[iddx]
        
        G00 <- iddx
        G00[iddx] <- (-(4 * z[iddx] + 4 * z[iddx] * lambda + 
                          (z[iddx] - 1) * lambda ^ 2) / ((2 + lambda) ^ 2 * lambda ^ 2)) *
          lambdaLink(eta, inverse = TRUE, deriv = 1)[iddx] ^ 2 +
          ((z[iddx] - 1) * lambda + 2 * z[iddx]) / (lambda * (2 + lambda)) *
          lambdaLink(eta, inverse = TRUE, deriv = 2)[iddx]
        
        t(as.data.frame(X) * weight * G00) %*% as.matrix(X)
      }
    )
  }

  validmu <- function(mu) {
    (sum(!is.finite(mu)) == 0) && all(1 > mu)
  }

  devResids <- function(y, eta, wt, ...) {
    z <- y - 1
    lambda <- lambdaLink(eta, inverse = TRUE)
    diff <- (z * log(lambda / 2 / (1 + lambda / 2)) + (1 - z) * log(1 / (1 + lambda / 2)))
    diff[diff > 0] <- -0
    
    ((-1) ^ y) * sqrt((-2 * wt * diff) * (y %in% 1:2))
  }

  pointEst <- function (pw, eta, contr = FALSE, y, ...) {
    if (isTRUE(bias_correction)) {
      # Bias-corrected Chao estimator (eq. 15, Poisson form)
      # Constant: 0.5 = a0 * a2 / a1^2 (Poisson: a0=1, a1=1, a2=1/2)
      is_intercept_only <- all(
        abs(eta[, 1] - eta[1, 1]) < 1e-8 * (1 + abs(eta[1, 1]))
      )
      if (is_intercept_only) {
        n  <- sum(pw)
        f1 <- sum(pw[y == 1])   # weight-aware singletons
        f2 <- sum(pw[y == 2])   # weight-aware doubletons
        f0_b <- 0.5 * f1 * (f1 - 1) / (f2 + 1)   # eq. 15 Poisson hidden count
        N <- n + f0_b
        if (contr) {
          return(pw * (N / sum(pw)))
        }
        return(N)
      } else {
        # ---- calibrated covariate branch ----
        # N = n + B12 * S, where S = sum_i pw_i * I(y_i in {1,2}) / g(lambda_i)
        # g(lambda) = lambda + lambda^2/2  (chao support {1,2})
        # B12 = (f1-1)/f1 * f2/(f2+1)     (weight-aware f-counts)
        n  <- sum(pw)
        f1 <- sum(pw[y == 1])
        f2 <- sum(pw[y == 2])
        B12 <- (f1 - 1) / f1 * (f2 / (f2 + 1))
        lambda <- lambdaLink(eta, inverse = TRUE)
        g_lam  <- lambda + lambda ^ 2 / 2
        S      <- sum(pw * (y %in% 1:2) / g_lam)
        f0_cal <- B12 * S
        # Separation / degeneracy guard: f2==0 => B12=0, S->Inf => 0*Inf=NaN
        if (f2 == 0 || !is.finite(f0_cal)) {
          warning(
            "bias_correction = TRUE with covariates: the rare-count ({1,2}) ",
            "logistic model is degenerate or separated (no doubletons in support); ",
            "the calibrated hidden-count contribution is not identified and is set to 0. ",
            "Consider bias_correction = FALSE or a penalized/Firth fit (not provided)."
          )
          f0_cal <- 0
        }
        N <- n + f0_cal
        if (contr) {
          # per-unit calibrated split: contr_i = pw_i + B12 * (conv_contr_i - pw_i)
          # conv_contr_i = pw_i * (1 + I(y_i in {1,2}) / g(lambda_i))
          contr_conv <- pw * (1 + (y %in% 1:2) / g_lam)
          return(pw + B12 * (contr_conv - pw))
        }
        return(N)
      }
    }
    # ---- existing conventional code, untouched ----
    lambda <- lambdaLink(eta, inverse = TRUE)
    N <- ((1 + (y %in% 1:2) / (lambda + (lambda ^ 2) / 2)) * pw)
    if(!contr) {
      N <- sum(N)
    }
    N
  }

  popVar <- function (pw, eta, cov, Xvlm, y, ...) {
    if (isTRUE(bias_correction)) {
      # Bias-corrected Chao variance (eq. 20 analogue for counts {1,2})
      # Constant: 0.5 = a0 * a2 / a1^2 (Poisson)
      is_intercept_only <- all(
        abs(eta[, 1] - eta[1, 1]) < 1e-8 * (1 + abs(eta[1, 1]))
      ) && NCOL(Xvlm) == 1L
      if (is_intercept_only) {
        n  <- sum(pw)
        f1 <- sum(pw[y == 1])   # weight-aware singletons
        f2 <- sum(pw[y == 2])   # weight-aware doubletons
        f0_b <- 0.5 * f1 * (f1 - 1) / (f2 + 1)   # eq. 15 Poisson hidden count
        V <- f0_b ^ 2 * (1 + (f1 + 2 * f2) ^ 2 / ((f1 + 1) * (f2 + 1))) / (f1 + f2)
        return(V)
      } else {
        # ---- calibrated covariate variance branch ----
        # V = B12^2 * delta_term + sum_{i in {1,2}} pw_i * (1 - p_i) * (1 + B12 * h_i)^2
        # delta_term: conventional f1-term from popVar (unchanged scalars)
        # h_i = 1 / g(lambda_i),  g = lambda + lambda^2/2
        # p_i = P(Y in {1,2}) = lambda*exp(-lambda) + lambda^2*exp(-lambda)/2
        f1_cnt <- sum(pw[y == 1])
        f2_cnt <- sum(pw[y == 2])
        B12    <- (f1_cnt - 1) / f1_cnt * (f2_cnt / (f2_cnt + 1))
        # Separation guard: if B12 is not finite or f2==0, return finite fallback
        if (f2_cnt == 0 || !is.finite(B12)) {
          return(0)
        }
        iddx   <- y %in% 1:2
        lambda <- lambdaLink(eta, inverse = TRUE)
        Xvlm   <- as.matrix(Xvlm)
        g_lam  <- lambda + lambda ^ 2 / 2
        prob   <- lambda * exp(-lambda) + lambda ^ 2 * exp(-lambda) / 2
        h_i    <- 1 / g_lam
        # delta (f1) term — identical scalars to conventional; scaled by B12^2
        d_vec  <- t((-lambdaLink(eta[, 1], inverse = TRUE, deriv = 1) * pw *
          as.numeric((lambda + 1) / (lambda ^ 2 / 2 + lambda) ^ 2))[iddx] %*%
          Xvlm[iddx, , drop = FALSE])
        delta_term <- as.numeric(t(d_vec) %*% as.matrix(cov) %*% d_vec)
        delta_term <- B12 ^ 2 * delta_term
        # HT term with (1 + B12 * h_i)^2 weight
        ht_term <- sum((pw * (1 - prob) * (1 + B12 * h_i) ^ 2)[iddx])
        V <- delta_term + ht_term
        # Guard: return non-negative finite variance
        if (!is.finite(V) || V < 0) {
          V <- 0
        }
        return(V)
      }
    }
    # ---- existing conventional code, untouched ----
    iddx <- y %in% 1:2
    lambda <- lambdaLink(eta, inverse = TRUE)
    Xvlm <- as.matrix(Xvlm)
    prob <- lambda * exp(-lambda) + (lambda ^ 2) * exp(-lambda) / 2

    f1 <- t((-lambdaLink(eta[,1], inverse = TRUE, deriv = 1) * pw *
      as.numeric((lambda+1)/(lambda^2/2+lambda)^2))[iddx] %*% Xvlm[iddx, , drop = FALSE])

    f1 <- t(f1) %*% as.matrix(cov) %*% f1

    f2 <- sum((pw * (1 - prob) * ((1 + exp(-lambda) / prob) ^ 2))[iddx])

    f1 + f2
  }
  
  simulate <- function(n, eta, lower = 0, upper = 2) {
    lambda <- lambdaLink(eta, inverse = TRUE)

    lb <- stats::ppois(lower, lambda)
    ub <- stats::ppois(upper, lambda)
    p_u <- stats::runif(n, lb, ub)
    sims <- stats::qpois(p_u, lambda)
    sims
  }

  dFun <- function (x, eta, type = "trunc") {
    if (missing(type)) type <- "trunc"
    lambda <- lambdaLink(eta, inverse = TRUE)
    
    switch (type,
      "trunc" = {
        stats::dpois(x = x, lambda = lambda) / 
        (1 - stats::dpois(x = 0, lambda = lambda))
      },
      "nontrunc" = stats::dpois(x = x, lambda = lambda)
    )
  }
  
  getStart <- expression(
    if (method == "IRLS") {
      etaStart <- cbind(
        (priorWeights * (observed == 2) + .5) / (priorWeights + 1)
      ) + offset
      etaStart <- family$links[[1]](2 * (etaStart / (1 - etaStart)))
    } else if (method == "optim") {
      init <- mean(((priorWeights * (observed == 2) + .5) / (priorWeights + 1))[observed %in% 1:2])
      coefStart <- rep(family$links[[1]](2 * init / (1 - init)), NCOL(variables))
    }
  )
  
  structure(
    list(
      makeMinusLogLike = minusLogLike,
      densityFunction  = dFun,
      links     = links,
      mu.eta    = mu.eta,
      valideta  = function (eta) {TRUE},
      variance  = variance,
      Wfun      = Wfun,
      funcZ     = funcZ,
      devResids = devResids,
      validmu   = validmu,
      pointEst  = pointEst,
      popVar    = popVar,
      family    = "chao",
      etaNames  = c("lambda"),
      simulate  = simulate,
      simulateLower = 0,
      simulateUpper = 2,
      getStart  = getStart
    ),
    class = c("singleRfamily", "family")
  )
}
