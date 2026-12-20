run_parallel <- function(X, FUN, cores = 1L) {
  if (cores > 1L && .Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl))
    # Workers start as bare R sessions: attach whatever packages the calling
    # session has attached (brglm2, arm, logistf, msqrob2, and so on), so unqualified
    # calls like brglmFit() resolve there too, not just qualified pkg::fun() calls.
    pkgs <- .packages()
    parallel::clusterCall(cl, function(pkgs) {
      for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
      NULL
    }, pkgs)
    parallel::clusterExport(cl, varlist = ls(globalenv()), envir = globalenv())
    parallel::parLapply(cl, X, FUN)
  } else {
    parallel::mclapply(X, FUN, mc.cores = cores)
  }
}

# Counts are proteins x samples, detections are peptides x samples.
collapse_D <- function(D,id,x) {
  Y <- rowsum(D,id,reorder=FALSE)
  k <- rowSums(D)
  m <- rowsum(cbind(total=rep(1,length(k)),always=k==ncol(D),never=k==0),id,reorder=FALSE)
  n <- m[,1]
  stopifnot(all(Y>=0),all(Y<=n),ncol(Y)==length(x),all(sort(unique(x))==0:1))
  list(Y=Y,n=n,x=x,always=m[,2],never=m[,3],z=colMeans(D))
}

# 1. baseline and common testing interface
fit_baseline <- function(y, n, X, priorCount = 0.1) {
f <- suppressWarnings(
  glm.fit(X, cbind(y, n - y) + priorCount, family = binomial())
  )

W <- f$weights
  
list(
  coef = f$coefficients,
  vcov = solve(crossprod(X * sqrt(W))), # (X'WX)-1
  dispersion = f$deviance / f$df.residual, # deviance-based, as msqrob2
  df=f$df.residual
)
}

# Empirical Bayes moderation across proteins, with an optional binomial floor.
# predict_excluded is used when the prior is learned on a subset of proteins
# but the test is still performed on every protein.
moderate_dispersion <- function(disp, df, bound = TRUE,
                                train = is.finite(disp) & df > 0,
                                predict_excluded = FALSE) {
  df <- rep_len(df, length(disp))
  # legacy = FALSE requests limma's newer hyperparameter estimation
  # (limma >= 3.64.0 / Bioconductor >= 3.21). Older limma has no such
  # argument and always used what is now called the legacy estimator, so
  # fall back to the plain call there instead of failing.
  sq <- if ("legacy" %in% names(formals(limma::squeezeVar))) {
    limma::squeezeVar(disp[train], df[train], legacy = FALSE)
  } else {
    limma::squeezeVar(disp[train], df[train])
  }

  if (predict_excluded) {
    a <- sq$df.prior
    h <- sq$var.prior
    stopifnot(length(a) == 1, length(h) == 1)
    post <- if (is.infinite(a)) rep(h, length(disp)) else (df * disp + a * h) / (df + a)
    stopifnot(max(abs(post[train] - sq$var.post)) < 1e-7)
    dfpost <- df + a
  } else {
    post <- dfpost <- rep(NA_real_, length(disp))
    post[train] <- sq$var.post
    dfpost[train] <- sq$df.prior + df[train]
  }

  hit <- bound & post < 1
  dfpost[which(hit)] <- Inf
  list(post = post, variance = ifelse(hit, 1, post), df = dfpost, hit = hit)
}

# Same result columns for every Wald contrast.
wald_results <- function(est, se, df, valid = TRUE) {
  t <- est / se
  t[!rep_len(valid, length(t))] <- NA_real_
  data.frame(est = est, se = se, df = df, t = t, p = 2 * pt(-abs(t), df))
}

# contrast interface for a list of per-protein fits.
test_contrast <- function(fits, L, bound = TRUE) {
  disp <- sapply(fits, `[[`, "dispersion")
  df <- sapply(fits, `[[`, "df")
  moderation <- moderate_dispersion(disp, df, bound)
  est <- sapply(fits, function(f) sum(L * f$coef))
  variance <- sapply(fits, function(f) drop(t(L) %*% f$vcov %*% L))
  se <- sqrt(variance) * sqrt(moderation$variance)
  wald_results(est, se, moderation$df)
}

# 2. Shared evaluation of p-values against simulated or real labels
# Apply the same testing thresholds to per-protein p-values from any method.
evaluate_tests <- function(p) {
  valid <- is.finite(p) & p >= 0 & p <= 1
  raw05 <- valid & p <= 0.05
  raw01 <- valid & p <= 0.01
  reject <- rep(FALSE, length(p))
  reject[valid] <- p.adjust(p[valid], method = "BH") <= 0.05
  list(valid = valid, raw05 = raw05, raw01 = raw01, reject = reject)
}

# Summarise one simulated dataset for one method.
# The All metrics include proteins without a finite p-value in the denominator.
simulation_metrics <- function(tests, null, moderate, switch_like) {
  tested_null <- tests$valid & null
  rejected <- tests$reject
  power <- function(group) if(any(group) && any(tests$valid)) mean(rejected[group]) else NA_real_

  c(n0 = sum(tested_null),
    fp5 = sum(tests$raw05[tested_null]),
    fp1 = sum(tests$raw01[tested_null]),
    type5 = mean(tests$raw05[tested_null]),
    type1 = mean(tests$raw01[tested_null]),
    fdp = if(!any(tests$valid)) NA_real_ else sum(rejected & null) / max(1, sum(rejected)),
    mod = power(tests$valid & moderate),
    sw = power(tests$valid & switch_like),
    modAll = power(moderate),
    swAll = power(switch_like))
}
