# --- Load packages ---
#
library("QFeatures")
library("dplyr")
library("tidyr")
library("ggplot2")
library("msqrob2")
library("stringr")
library("ExploreModelMatrix")
library("MsCoreUtils")
library("matrixStats")
library("patchwork")
library("kableExtra")
library("ComplexHeatmap")
library("purrr")
library("tibble")
library("scater")
install.packages(c(
 "limma",
 "arm",
 "brglm2",
 "logistf",
 "lme4"
))
library("ggcorrplot")
library("limma")
library("arm")
library("brglm2")
library("logistf")
library("lme4")
#
# # --- Parallelisation ---
#
library("BiocParallel")
register(SerialParam())


# --- Simulation ---

source("evaluation.R", local = TRUE)

# RQ1-specific fitters

fit_bayes <- function(y, n, X) {
  f <- suppressWarnings(
    arm::bayesglm(cbind(y, n - y) ~ X[, -1], family = binomial())
  )
  
  V <- vcov(f)
  
  list(
    coef = f$coefficients,
    vcov = V, # (X'WX+P)-1
    dispersion = f$deviance / f$df.residual, # deviance-based, as msqrob2
    df=f$df.residual
  )
}

fit_bayes_withoutscale <- function(y, n, X) {
  f <- suppressWarnings(
    arm::bayesglm(cbind(y, n - y) ~ X[, -1], family = binomial(), scale=FALSE)
  )
  
  V <- vcov(f)
  
  list(
    coef = f$coefficients,
    vcov = V, # (X'WX+P)-1
    dispersion = f$deviance / f$df.residual, # deviance-based, as msqrob2
    df=f$df.residual
  )
}

fit_firth_MPL_Jeffreys <- function(y, n, X) {
  f <- suppressWarnings(
    brglmFit(x=X, y=cbind(y, n - y), family = binomial(), control = brglmControl(type = "MPL_Jeffreys"))
  )
  
  W <- f$weights
  
  list(
    coef = f$coefficients,
    vcov = solve(crossprod(X * sqrt(W))), # (X'WX)-1
    dispersion = f$deviance / f$df.residual, # deviance-based, as msqrob2
    df=f$df.residual
  )
}

fit_firth_AS_mean <- function(y, n, X) {
  f <- suppressWarnings(
    brglmFit(x=X, y=cbind(y, n - y), family = binomial(), control = brglmControl(type = "AS_mean"))
  )
  
  W <- f$weights
  
  list(
    coef = f$coefficients,
    vcov = solve(crossprod(X * sqrt(W))), # (X'WX)-1
    dispersion = f$deviance / f$df.residual, # deviance-based, as msqrob2
    df=f$df.residual
  )
}

fit_firth_logistf <- function(y, n, X) {
  y_bin <- c(rep(1, length(y)), rep(0, length(y)))
  w_bin <- c(y, n - y)
  X_bin <- rbind(X, X)
  
  keep <- w_bin > 0
  y_bin <- y_bin[keep]
  w_bin <- w_bin[keep]
  X_bin <- X_bin[keep, , drop = FALSE]
  
  if (colnames(X_bin)[1] == "(Intercept)") {
    f <- suppressWarnings(logistf(y_bin ~ X_bin[, -1, drop = FALSE], weights = w_bin, firth = TRUE))
  } else {
    f <- suppressWarnings(logistf(y_bin ~ -1 + X_bin, weights = w_bin, firth = TRUE))
  }
  
  est <- as.numeric(coef(f))
  names(est) <- colnames(X)
  V <- as.matrix(vcov(f))
  dimnames(V) <- list(colnames(X), colnames(X))
  
  p_hat <- plogis(drop(X %*% est))
  dev <- 2 * sum(
    y * log(pmax(y / (n * p_hat), 1e-10)) +
      (n - y) * log(pmax((n - y) / (n * (1 - p_hat)), 1e-10))
  )
  
  list(
    coef = est,
    vcov = V,
    dispersion = dev / (nrow(X) - ncol(X)),
    df = nrow(X) - ncol(X),
    plrt_p = setNames(f$prob, colnames(X)),
    ci_lower = setNames(f$ci.lower, colnames(X)),
    ci_upper = setNames(f$ci.upper, colnames(X))
  )
}

fit_firth_IRLS <- function(y, n, X, tol = 1e-8, maxit = 200) {
  X <- as.matrix(X)
  betas <- rep(0, ncol(X))
  converged <- FALSE
  
  for (iteration in seq_len(maxit)) {
    # Linear predictor and predicted binomial probabilities
    eta <- pmin(pmax(drop(X %*% betas), -30), 30)
    p <- plogis(eta)
    
    # IRLS weights (floor slightly above 0 for numerical stability under separation)
    w <- pmax(n * p * (1 - p), 1e-12)
    
    # Weighted design matrix and hat matrix diagonal (leverages h_i)
    Xw <- X * sqrt(w)
    xtwx <- crossprod(Xw)
    xtwx_inv <- tryCatch(
      solve(xtwx),
      error = function(e) MASS::ginv(xtwx)
    )
    h <- rowSums((Xw %*% xtwx_inv) * Xw)
    h <- pmin(pmax(h, 0), 1 - 1e-12)
    
    # Firth score adjustment: equivalent to adding h_i / 2 successes and h_i / 2 failures
    # (or subtracting h_i * (p_i - 0.5) from the score equation)
    a <- h * (0.5 - p)
    
    # Modified working response for weighted least squares update
    z <- eta + (y - n * p + a) / w
    fit_wls <- lm.wfit(x = X, y = z, w = w)
    betas_new <- fit_wls$coefficients
    
    if (any(!is.finite(betas_new))) break
    
    if (max(abs(betas_new - betas)) < tol) {
      betas <- betas_new
      converged <- TRUE
      break
    }
    
    betas <- betas_new
  }
  
  names(betas) <- colnames(X)
  attr(betas, "converged") <- converged
  return(betas)
}