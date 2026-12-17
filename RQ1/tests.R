source("evaluation.R", local = TRUE)
source("RQ1/fit_baselines.R", local = TRUE)

# --- Cache for the slow computations (saved in results/RQ1/*.rds) ---
# A saved result is reused only if its inputs (`deps`) and the code files it depends on
# are unchanged, otherwise it is recomputed and saved again.
use_cache <- TRUE
cache_dir <- file.path("results", "RQ1")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
code_files <- Filter(file.exists, c("evaluation.R", "data.R", "RQ1/fit_baselines.R", "RQ2/species.R"))

cached <- function(name, deps, expr) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeBin(serialize(list(deps, unname(tools::md5sum(code_files))), NULL, version = 2), tmp)
  key <- unname(tools::md5sum(tmp))
  path <- file.path(cache_dir, paste0(name, ".rds"))
  if (use_cache && file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key)) return(saved$value)
  }
  value <- expr
  saveRDS(list(key = key, value = value), path)
  value
}

# Original RQ1 simulator
simulate_dataset <- function(nProt, nPerGroup, npep, alpha, beta, sdPep, sdSample) {
  x <- rep(0:1, each = nPerGroup)
  u <- rnorm(length(x), 0, sdSample) # shared by all proteins
  y <- t(sapply(seq_len(nProt), function(i){
    b <- rnorm(npep[i], 0, sdPep)
    eta <- outer(alpha[i] + b, beta[i] * x + u, "+")
    colSums (matrix(rbinom(length(eta), 1, plogis(eta)), nrow = npep[i]))
  }))
  list(y = y, n = npep, x = x, truth = beta != 0)
}

# Suggested factors (do not run the full factorial blindly; motivate your choices):
#
# |Factor-----------------------------|Levels
# |samples per group------------------|3, 5, 10
# |peptides per protein n-------------|1, 2, 5, 10, 30 (or drawn from the pe/CPTAС distribution)
# |peptide heterogeneity σb-----------|0, 1, 3
# |sample effect ou-------------------|0, 0.5
# |effect B---------------------------|0 (null), moderate (e.g. 1-2), on/off (large enough to cause separation)
#
# Use enough null proteins to estimate type I error at a = 0.05 and 0.01 precisely, and mix null
# and non-null proteins in one dataset to evaluate FDR (the empirical Bayes moderation uses all
# proteins).

# # Code from description of project
#
# ### fit_baseline
# The shared baseline fitter is defined in `evaluation.R`.
#
# ### Evaluation harness
# The shared contrast and evaluation functions are defined in `evaluation.R`.

# --- Reproduce the results of Section 1 with the given code ---

n_toydata <- 10
counts_toydata <- c(0, 0, 0, 10, 10, 10)
condition_toydata <- factor(c("A", "A", "A", "B", "B", "B"))
design_toydata <- model.matrix(~ condition_toydata)

fits_toydata_001 <- fit_baseline(counts_toydata,n_toydata,design_toydata, priorCount = 0.01)
fits_toydata_01 <- fit_baseline(counts_toydata,n_toydata,design_toydata)
fits_toydata_05 <- fit_baseline(counts_toydata,n_toydata,design_toydata, priorCount = 0.5)
fits_td <- list(fits_toydata_001,fits_toydata_01,fits_toydata_05)

#test_contrast(fits_td, L=c(0,1))

# --- BayesGlm ---

fits_toydata_bayes <- fit_bayes(counts_toydata,n_toydata,design_toydata)
fits_toydata_bayes_withoutscale <- fit_bayes_withoutscale(counts_toydata,n_toydata,design_toydata)
fits_td_bayes <- list(fits_toydata_bayes, fits_toydata_bayes_withoutscale)

#test_contrast(fits_td_bayes, L=c(0,1))

# --- Firth's penalized likelihood ---

fits_toydata_MPL_Jeffreys <- fit_firth_MPL_Jeffreys(y=counts_toydata,n=n_toydata,X=design_toydata)
fits_toydata_AS_mean <- fit_firth_AS_mean(counts_toydata,n_toydata,design_toydata)
fits_toydata_logistf <- fit_firth_logistf(counts_toydata,n_toydata,design_toydata)
fits_td_firth <- list(fits_toydata_MPL_Jeffreys, fits_toydata_AS_mean, fits_toydata_logistf)

#test_contrast(fits_td_firth, L=c(0,1))

# Compare Wald test vs Penalised Likelihood Ratio Test (PLRT) and Profile CI from logistf
wald_res <- test_contrast(list(fits_toydata_logistf), L = c(0, 1))

data.frame(
  Method = c("Firth (logistf) - Wald", "Firth (logistf) - PLRT"),
  Estimate = unname(fits_toydata_logistf$coef["condition_toydataB"]),
  CI_lower = c(
    wald_res$est - qnorm(0.975) * wald_res$se,
    unname(fits_toydata_logistf$ci_lower["condition_toydataB"])
  ),
  CI_upper = c(
    wald_res$est + qnorm(0.975) * wald_res$se,
    unname(fits_toydata_logistf$ci_upper["condition_toydataB"])
  ),
  p_value = c(
    wald_res$p,
    unname(fits_toydata_logistf$plrt_p["condition_toydataB"])
  )
)

# --- Bonus: implement IRWL ---
# We will modify the code from 2020 SGA course notes:

#fit_firth_IRLS(y=counts_toydata,n=n_toydata,X=design_toydata)

fit_own <- fit_firth_IRLS(
  y = counts_toydata,
  n = n_toydata,
  X = design_toydata
)

fit_reference <- brglm2::brglmFit(
  x = design_toydata,
  y = cbind(counts_toydata, n_toydata - counts_toydata),
  family = binomial(),
  control = brglm2::brglmControl(type = "AS_mean")
)

comparison <- data.frame(
  own_IRLS = as.numeric(fit_own),
  brglm2 = as.numeric(fit_reference$coefficients)
)

rownames(comparison) <- colnames(design_toydata)

comparison$difference <- comparison$own_IRLS - comparison$brglm2

#comparison

# --- Test our 3 approach on datasets ---
# Let us create a function to compare our approaches:

compare_separation <- function(y, n, X) {
  
  fits_data_001 <- fit_baseline(y,n,X, priorCount = 0.01)
  fits_data_01 <- fit_baseline(y,n,X, priorCount = 0.1)
  fits_data_05 <- fit_baseline(y,n,X, priorCount = 0.5)
  fits_data_bayes <- fit_bayes(y,n,X)
  fits_data_bayes_withoutscale <- fit_bayes_withoutscale(y,n,X)
  fits_data_MPL_Jeffreys <- fit_firth_MPL_Jeffreys(y,n,X)
  fits_data_AS_mean <- fit_firth_AS_mean(y,n,X)
  fits_data_logistf <- fit_firth_logistf(y,n,X)
  
  fits_td <- list(fits_data_001,fits_data_01,fits_data_05, fits_data_bayes, fits_data_bayes_withoutscale, fits_data_MPL_Jeffreys, fits_data_AS_mean, fits_data_logistf)
  
  table_data <- test_contrast(fits_td, L=c(0,1))[, c("est", "se", "t")]
  rownames(table_data) <- c("priorCounts: 0.01", "priorCounts: 0.1", "priorCounts: 0.5", "bayesGlm", "bayesGlm without scale", "Firth MPL_Jeffreys", "Firth AS_mean", "Firth logistf")
  
  colnames(table_data) <- c("Log odds ratio", "SE", "Wald z")
  
  table_data
}

# --- Toy dataset ---

#compare_separation(counts_toydata,n_toydata,design_toydata)

# --- RQ1 Checks, Simulation & Real Data ---
# Everything below this line is the RQ1 simulation / real-data part.
# Part A: functions (LR test in the shared harness, simulation, metrics)
# Part B: analyses (n-peptide check, invariance, prior scale, simulation, real data)

# The cache must also be invalidated when the code in this file changes.
code_files <- unique(c(code_files, "RQ1/tests.R"))

# Part A. Functions
# Only single-degree-of-freedom contrasts are used (two groups, L = c(0, 1)).
# The shared fitters (evaluation.R, RQ1/fit_baselines.R) are reused unchanged.

## 1. Helpers
# Design of the reduced model for H0: L'beta = 0. The columns of MASS::Null(L)
# span all beta with L'beta = 0, so X %*% Null(L) is the reduced design.
# For two groups and L = c(0, 1) this is the intercept-only design.
reduced_design <- function(X, L) X %*% MASS::Null(L)

# (Quasi-)complete separation: in at least one group (distinct row of X) all
# samples have y = 0 or all samples have y = n.
is_separated <- function(y, n, X) {
  key <- apply(X, 1, paste, collapse = "_")
  any(tapply(y == 0, key, all) | tapply(y == n, key, all))
}

# Binomial log-likelihood without the constant (works for non-integer counts).
binom_ll <- function(y, n, p) sum(y * log(p) + (n - y) * log(1 - p))

# Jeffreys-penalised log-likelihood: l(beta) + 1/2 log|X'WX| at the fitted p.
firth_pll <- function(y, n, X, p) {
  W <- n * p * (1 - p)
  binom_ll(y, n, p) +
    0.5 * as.numeric(determinant(crossprod(X * sqrt(W)), logarithm = TRUE)$modulus)
}

## 2. Fitters with a likelihood ratio statistic (same interface + lr, sep)
# Pseudo-count baseline + LR statistic on the same pseudo-count data.
fit_baseline_lr <- function(y, n, X, L = c(0, 1), priorCount = 0.1) {
  out <- fit_baseline(y, n, X, priorCount = priorCount)     # shared, unchanged
  yy <- cbind(y, n - y) + priorCount
  full <- suppressWarnings(glm.fit(X, yy, family = binomial()))
  red  <- suppressWarnings(glm.fit(reduced_design(X, L), yy, family = binomial()))
  out$lr <- max(red$deviance - full$deviance, 0)
  out$sep <- is_separated(y, n, X)
  out
}

# Firth (brglm2, MPL_Jeffreys) + penalised LR statistic, as in logistf
# (Heinze and Schemper 2002): PLR = 2 * {l*(beta_hat) - l*(beta_0)}, where BOTH
# models use the penalty of the FULL model, 1/2 log|X'W X|, and beta_0
# maximises that penalised likelihood under the constraint L'beta = 0.
# (Fitting the reduced model with its own, smaller penalty gives a different,
# non-nested statistic.) Checked against logistf on the toy data.
fit_firth_lr <- function(y, n, X, L = c(0, 1)) {
  out <- fit_firth_MPL_Jeffreys(y, n, X)                     # shared, unchanged
  N <- MASS::Null(L)                                         # beta = N %*% gamma
  negpll <- function(gamma) {
    p <- plogis(pmin(pmax(drop(X %*% (N %*% gamma)), -30), 30))
    -firth_pll(y, n, X, p)
  }
  start <- drop(MASS::ginv(N) %*% out$coef)
  red <- if (length(start) == 1) {
    optimize(negpll, interval = c(-30, 30))$objective
  } else {
    optim(start, negpll, method = "BFGS")$value
  }
  p1 <- plogis(drop(X %*% out$coef))
  out$lr <- max(2 * (firth_pll(y, n, X, p1) + red), 0)
  out$sep <- is_separated(y, n, X)
  out
}

# Wald-only fitters: just add the separation flag.
with_sep <- function(fitter) {
  function(y, n, X, L = c(0, 1)) {
    out <- fitter(y, n, X)
    out$sep <- is_separated(y, n, X)
    out
  }
}

## 3. Shared harness extension: (quasi-)likelihood ratio test
# moderate = TRUE: quasi-likelihood F test F = LR / phi_post, with the SAME
# empirical Bayes moderation and bound as test_contrast() (so Wald and LR
# differ only in the test statistic). With the bound the df are Inf and the
# test is a chi-square test.
# moderate = FALSE: plain binomial LR test (phi = 1), as logistf reports it.
test_lr <- function(fits, bound = TRUE, moderate = TRUE) {
  lr <- sapply(fits, `[[`, "lr")
  if (!moderate) {
    return(data.frame(stat = lr, df = Inf, p = pchisq(lr, 1, lower.tail = FALSE)))
  }
  disp <- sapply(fits, `[[`, "dispersion")
  df <- sapply(fits, `[[`, "df")
  m <- moderate_dispersion(disp, df, bound)
  Fstat <- lr / m$variance
  p <- ifelse(is.infinite(m$df), pchisq(Fstat, 1, lower.tail = FALSE),
              pf(Fstat, 1, m$df, lower.tail = FALSE))
  data.frame(stat = Fstat, df = m$df, p = p)
}

## 4. Methods compared in RQ1
# Each fitter is run once per protein; one fit can give a Wald and an LR test.
rq1_fitters <- list(
  pc0.01  = function(y, n, X, L) fit_baseline_lr(y, n, X, L, priorCount = 0.01),
  pc0.1   = function(y, n, X, L) fit_baseline_lr(y, n, X, L, priorCount = 0.1),
  pc0.5   = function(y, n, X, L) fit_baseline_lr(y, n, X, L, priorCount = 0.5),
  bayes   = with_sep(fit_bayes),
  bayes_u = with_sep(fit_bayes_withoutscale),
  firth   = fit_firth_lr
)

# fitter -> tests. "wald" = test_contrast(); "qlr" = test_lr(moderate = TRUE);
# "lr1" = test_lr(moderate = FALSE).
rq1_tests <- list(
  pc0.01_wald  = c("pc0.01", "wald"),
  pc0.1_wald   = c("pc0.1", "wald"),   # msqrob2 default
  pc0.5_wald   = c("pc0.5", "wald"),
  pc0.1_qlr    = c("pc0.1", "qlr"),
  bayes_wald   = c("bayes", "wald"),
  bayes_u_wald = c("bayes_u", "wald"),
  firth_wald   = c("firth", "wald"),
  firth_qplr   = c("firth", "qlr"),
  firth_plr1   = c("firth", "lr1")     # as logistf: no dispersion
)

# Fit every protein with every fitter, then run every test.
# Returns one row per protein x test.
run_rq1_methods <- function(Y, n, X, L = c(0, 1), bound = TRUE) {
  fits <- lapply(rq1_fitters, function(fitter) {
    lapply(seq_len(nrow(Y)), function(i) fitter(Y[i, ], n[i], X, L))
  })
  res <- lapply(names(rq1_tests), function(tname) {
    fname <- rq1_tests[[tname]][1]; type <- rq1_tests[[tname]][2]
    fl <- fits[[fname]]
    wald <- test_contrast(fl, L, bound = bound)
    m <- moderate_dispersion(sapply(fl, `[[`, "dispersion"), sapply(fl, `[[`, "df"), bound)
    p <- switch(type,
                wald = wald$p,
                qlr  = test_lr(fl, bound, moderate = TRUE)$p,
                lr1  = test_lr(fl, bound, moderate = FALSE)$p)
    data.frame(protein = seq_len(nrow(Y)), method = tname,
               est = wald$est, se = wald$se, p = p,
               at_bound = m$hit, raw_disp = sapply(fl, `[[`, "dispersion"),
               sep = sapply(fl, `[[`, "sep"))
  })
  do.call(rbind, res)
}

## 5. Simulation
# simulate_dataset() is defined above (original simulator, unchanged).
# Protein composition of one simulated dataset (fixed across settings):
# null:     beta = 0,   alpha ~ U(-3, 3)  (detection ~5% to ~95%)
# moderate: beta = 1.5, alpha ~ U(-3, 3)
# on/off:   beta = 7,   alpha ~ U(-6, -4) (almost absent in group 0,
#           logit 1 to 3 in group 1) -> produces (quasi-)separation
# n per protein cycles through 1, 2, 5, 10, 30 within each class.
sim_proteins <- function(nNull = 300, nMod = 100, nOnOff = 100,
                         npep_levels = c(1, 2, 5, 10, 30), beta_mod = 1.5,
                         beta_onoff = 7) {
  type <- rep(c("null", "moderate", "onoff"), c(nNull, nMod, nOnOff))
  npep <- unlist(lapply(c(nNull, nMod, nOnOff),
                        function(k) rep(npep_levels, length.out = k)))
  alpha <- ifelse(type == "onoff", runif(length(type), -6, -4), runif(length(type), -3, 3))
  beta <- c(null = 0, moderate = beta_mod, onoff = beta_onoff)[type]
  data.frame(type = type, npep = npep, alpha = alpha, beta = unname(beta))
}

# One simulated dataset, reproducible from (seed, r). RQ3 calls this too, so
# that RQ1 and RQ3 methods are compared on exactly the same datasets.
sim_one <- function(nPerGroup, sdPep, sdSample, seed, r, ...) {
  set.seed(seed * 1000 + r)
  prot <- sim_proteins(...)
  sim <- simulate_dataset(nrow(prot), nPerGroup, prot$npep, prot$alpha,
                          prot$beta, sdPep, sdSample)
  list(prot = prot, sim = sim, X = model.matrix(~ factor(sim$x)))
}

# Run R independent datasets for one setting. Each replicate draws new protein
# parameters, new peptide effects AND a new sample effect u_j (u_j is shared by
# all proteins of a dataset, so type I error must be averaged over datasets).
run_setting <- function(nPerGroup, sdPep, sdSample, R = 20, seed = 1,
                        cores = getOption("rq1.cores", 1L), ...) {
  # seeds are set per replicate, so results do not depend on `cores`
  out <- run_parallel(seq_len(R), function(r) {
    ds <- sim_one(nPerGroup, sdPep, sdSample, seed, r, ...)
    prot <- ds$prot; sim <- ds$sim
    res <- run_rq1_methods(sim$y, sim$n, ds$X)
    det_rate <- rowMeans(sim$y / sim$n)
    cbind(rep = r, res,
          type = prot$type[res$protein], npep = prot$npep[res$protein],
          beta = prot$beta[res$protein], det_rate = det_rate[res$protein])
  }, cores = cores)
  out <- do.call(rbind, out)
  cbind(nPerGroup = nPerGroup, sdPep = sdPep, sdSample = sdSample, out)
}

# Metrics for one setting x method, using the shared evaluate_tests() and
# simulation_metrics() per replicate (BH is applied within each dataset).
summarise_setting <- function(res) {
  by_method <- split(res, res$method)
  out <- lapply(by_method, function(d) {
    per_rep <- lapply(split(d, d$rep), function(dr) {
      tests <- evaluate_tests(dr$p)
      simulation_metrics(tests, dr$type == "null", dr$type == "moderate",
                         dr$type == "onoff")
    })
    pr <- do.call(rbind, per_rep)
    null <- d$type == "null" & is.finite(d$p)
    data.frame(
      method   = d$method[1],
      type1_05 = mean(d$p[null] <= 0.05),          # pooled over replicates
      type1_01 = mean(d$p[null] <= 0.01),
      FDP      = mean(pr[, "fdp"]),                # mean over replicates
      pow_mod  = mean(pr[, "modAll"]),             # BH 5%, all proteins in denominator
      pow_onoff = mean(pr[, "swAll"]),
      at_bound = mean(d$at_bound, na.rm = TRUE),
      sep      = mean(d$sep),
      failed   = mean(!is.finite(d$p))
    )
  })
  do.call(rbind, out)
}

# Type I error at alpha = 0.05 by number of peptides and by detection rate.
type1_strata <- function(res) {
  d <- res[res$type == "null" & is.finite(res$p), ]
  d$det_class <- cut(d$det_rate, c(-Inf, 0.2, 0.8, Inf),
                     labels = c("sparse (<0.2)", "mid", "dense (>0.8)"))
  by_n <- aggregate(p ~ method + npep, d, function(p) mean(p <= 0.05))
  by_det <- aggregate(p ~ method + det_class, d, function(p) mean(p <= 0.05))
  list(by_n = reshape(by_n, idvar = "method", timevar = "npep", direction = "wide"),
       by_det = reshape(by_det, idvar = "method", timevar = "det_class", direction = "wide"))
}

# Bias and spread of the log odds ratio for moderate proteins. Only meaningful
# when sdPep = sdSample = 0: otherwise the protein-level (marginal) log OR is
# smaller than the peptide-level beta (non-collapsibility of the logit).
estimation_summary <- function(res) {
  d <- res[res$type == "moderate" & is.finite(res$est) & !grepl("qlr|qplr|plr1", res$method), ]
  do.call(rbind, lapply(split(d, d$method), function(dm) data.frame(
    method = dm$method[1], bias = mean(dm$est - dm$beta),
    median_err = median(dm$est - dm$beta), sd = sd(dm$est))))
}

## 6. Real data
# Peptide detection matrix D (peptides x samples) + protein ids -> counts.
counts_from_D <- function(D, id) {
  Y <- rowsum(D, id)
  n <- as.numeric(table(id)[rownames(Y)])
  list(Y = Y, n = n)
}

# Per-method summary on a real dataset with known positives (truth) or a mock
# comparison (truth = all FALSE).
summarise_real <- function(res, truth) {
  do.call(rbind, lapply(split(res, res$method), function(d) {
    tests <- evaluate_tests(d$p)
    tp <- truth[d$protein]
    data.frame(method = d$method[1],
               n_tested = sum(tests$valid),
               raw05_pos = sum(tests$raw05 & tp), raw05_neg = sum(tests$raw05 & !tp),
               BH05_pos = sum(tests$reject & tp), BH05_neg = sum(tests$reject & !tp),
               fp_rate_neg = mean(tests$raw05[tests$valid & !tp]),
               at_bound = mean(d$at_bound, na.rm = TRUE), sep = mean(d$sep))
  }))
}

# Part B. Analyses
## 1. Effect of number of peptides (n = 1, 2, 5, 10, 30) & single-peptide check
# The results are saved (not printed): sep_out[["n = 1"]], sep_out[["n = 2"]], ...
n_values <- c(1, 2, 5, 10, 30)
sep_out <- cached("sep_out", deps = list(n_values, design_toydata, deparse(compare_separation, control = NULL)), {
  out <- list()
  for (nn in n_values) {
    y_curr <- c(0, 0, 0, nn, nn, nn)
    out[[paste0("n = ", nn)]] <- compare_separation(y_curr, nn, design_toydata)
  }
  out
})

## 2. Parameterisation invariance: bayesglm vs Firth (3 groups: A = 0/10, B = 10/10, C = 10/10)
y_3grp <- c(0, 0, 0, 10, 10, 10, 10, 10, 10)
g_A <- factor(rep(c("A", "B", "C"), each = 3), levels = c("A", "B", "C"))
g_B <- factor(rep(c("A", "B", "C"), each = 3), levels = c("B", "A", "C"))
X_A <- model.matrix(~ g_A)
X_B <- model.matrix(~ g_B)

check_inv <- function(fit_fun, name) {
  bA <- as.numeric(fit_fun(y_3grp, 10, X_A)$coef)
  bB <- as.numeric(fit_fun(y_3grp, 10, X_B)$coef)
  data.frame(
    method = name,
    ref = c("A", "B"),
    A = round(c(bA[1], bB[1] + bB[2]), 2),
    B = round(c(bA[1] + bA[2], bB[1]), 2),
    C = round(c(bA[1] + bA[3], bB[1] + bB[3]), 2),
    C_minus_B = round(c(bA[3] - bA[2], bB[3]), 2)
  )
}

inv_out <- rbind(
  check_inv(fit_bayes, "bayesglm"),
  check_inv(fit_firth_MPL_Jeffreys, "Firth (brglm2)"),
  check_inv(fit_firth_logistf, "Firth (logistf)")
)

## 3. Sensitivity to the Cauchy prior scale in bayesglm (Hauck-Donner check)
# Same fit and variance as fit_bayes(): posterior mode with vcov(bayesglm), i.e.
# (X'WX + P)^-1 including the prior, and no dispersion (phi = 1), as in the
# teacher's slides (reproduces 10.25 / 3.33, 10.36 / 3.27, 11.58 / 2.68).
scale_out <- do.call(rbind, lapply(c(1, 2.5, 10), function(sc) {
  f <- suppressWarnings(arm::bayesglm(
    cbind(counts_toydata, n_toydata - counts_toydata) ~ design_toydata[, -1],
    family = binomial(), prior.scale = sc))
  est <- unname(coef(f)[2]); se <- sqrt(vcov(f)[2, 2])
  data.frame(prior.scale = sc, logOR = round(est, 2), SE = round(se, 2),
             Wald_z = round(est / se, 2))
}))

## 4. Simulation (type I error, FDP, power, Wald vs LR, bias, diagnostics)
# Targeted settings instead of the full factorial (motivation in the report):
# A: binomial reference (no peptide or sample effects)
# B/C: peptide heterogeneity only (underdispersion)
# D: peptide heterogeneity + shared sample effect (main setting)
# E/F: as D with 5 and 10 samples per group
# 20 datasets per setting, 500 proteins per dataset (300 null, 100 moderate,
# 100 on/off), i.e. 6000 null proteins per setting.
sim_settings <- data.frame(
  setting   = c("A", "B", "C", "D", "E", "F"),
  nPerGroup = c(3, 3, 3, 3, 5, 10),
  sdPep     = c(0, 1, 3, 1, 1, 1),
  sdSample  = c(0, 0, 0, 0.5, 0.5, 0.5))
sim_R <- 20
options(rq1.cores = parallel::detectCores() - 1)
sim_rq1 <- cached("sim_rq1", deps = list(sim_settings, sim_R), {
  do.call(rbind, lapply(seq_len(nrow(sim_settings)), function(k) {
    s <- sim_settings[k, ]
    cbind(setting = s$setting,
          run_setting(s$nPerGroup, s$sdPep, s$sdSample, R = sim_R, seed = k))
  }))
})

sim_summary <- do.call(rbind, lapply(split(sim_rq1, sim_rq1$setting), function(d) {
  cbind(setting = d$setting[1], summarise_setting(d))
}))
rownames(sim_summary) <- NULL
type1_D <- type1_strata(sim_rq1[sim_rq1$setting == "D", ])   # by n and detection rate
est_A <- estimation_summary(sim_rq1[sim_rq1$setting == "A", ]) # bias only where beta is the estimand

## 5. Real data: pe (a vs e), CPTAC (6A vs 6B), cancer mock (OR samples)
# Inputs are built by data.R (shared). Counts are the number of detected
# peptides per protein and sample, aggregated from the peptide detection matrix.
pe_data <- readRDS("results/pe.rds")
cptac_data <- readRDS("results/cptac.rds")
mock_data <- readRDS("results/mock.rds")
data("pe", package = "msqrob2", envir = environment()) # raw QFeatures object, for Gene.names only

# pe: E. coli proteins are spiked in (true positives), human proteins are not.
# E. coli gene symbols start with a lower-case letter (ileS, aceF), human ones
# with an upper-case letter. 
pe_genes <- as.data.frame(rowData(pe[["peptide"]])[, c("Proteins", "Gene.names")])
pe_gene <- pe_genes$Gene.names[match(rownames(pe_data$Y), pe_genes$Proteins)]
pe_is_ecoli <- grepl("^[a-z]", pe_gene)
pe_ae <- pe_data$group %in% c("a", "e")      # lowest vs highest spike-in
X_pe <- model.matrix(~ factor(pe_data$group[pe_ae], levels = c("a", "e")))
Y_pe_ae <- pe_data$Y[, pe_ae]
npep_pe <- pe_data$n

cptac_cnt <- collapse_D(cptac_data$D, cptac_data$id, cptac_data$group)
cptac_is_ups <- grepl("_UPS$", rownames(cptac_cnt$Y))
X_cptac <- model.matrix(~ factor(cptac_data$group))

mock_cnt <- counts_from_D(mock_data$D, mock_data$id)
n_splits <- 10
mock_designs <- lapply(seq_len(n_splits), function(s) {
  set.seed(100 + s)
  model.matrix(~ factor(sample(rep(0:1, length.out = ncol(mock_cnt$Y)))))
})

real_rq1 <- cached("real_rq1", deps = list(Y_pe_ae, npep_pe, X_pe, cptac_cnt, X_cptac,
                                           mock_cnt, mock_designs), {
                                             list(
                                               pe = summarise_real(run_rq1_methods(Y_pe_ae, npep_pe, X_pe), pe_is_ecoli),
                                               cptac = summarise_real(run_rq1_methods(cptac_cnt$Y, cptac_cnt$n, X_cptac), cptac_is_ups),
                                               mock = lapply(mock_designs, function(Xs) {
                                                 summarise_real(run_rq1_methods(mock_cnt$Y, mock_cnt$n, Xs),
                                                                rep(FALSE, nrow(mock_cnt$Y)))
                                               })
                                             )
                                           })

# Mock: average over the random splits
mock_rq1 <- aggregate(cbind(raw05_neg, BH05_neg, fp_rate_neg) ~ method,
                      do.call(rbind, real_rq1$mock), mean)

## Export. Flat CSV summaries for report.qmd, so it can read.csv() these
## instead of sourcing this whole script (and its heavy package dependencies)
## on every render. 
write.csv(test_contrast(fits_td, L = c(0, 1)),
          file.path(cache_dir, "toy_pseudocount.csv"), row.names = FALSE)
write.csv(test_contrast(fits_td_bayes, L = c(0, 1)),
          file.path(cache_dir, "toy_bayes.csv"), row.names = FALSE)
write.csv(test_contrast(fits_td_firth, L = c(0, 1)),
          file.path(cache_dir, "toy_firth.csv"), row.names = FALSE)
write.csv(comparison, file.path(cache_dir, "irls_comparison.csv"), row.names = FALSE)

sep_z <- sapply(sep_out, function(d) d[, "Wald z"])
rownames(sep_z) <- rownames(sep_out[[1]])
write.csv(data.frame(method = rownames(sep_z), sep_z, check.names = FALSE),
          file.path(cache_dir, "sep_z.csv"), row.names = FALSE)

write.csv(inv_out, file.path(cache_dir, "inv_out.csv"), row.names = FALSE)
write.csv(scale_out, file.path(cache_dir, "scale_out.csv"), row.names = FALSE)
write.csv(sim_settings, file.path(cache_dir, "sim_settings.csv"), row.names = FALSE)
write.csv(sim_summary, file.path(cache_dir, "sim_summary.csv"), row.names = FALSE)
write.csv(type1_D$by_n, file.path(cache_dir, "type1_by_n.csv"), row.names = FALSE)
write.csv(est_A, file.path(cache_dir, "est_A.csv"), row.names = FALSE)
write.csv(real_rq1$pe, file.path(cache_dir, "real_rq1_pe.csv"), row.names = FALSE)
write.csv(real_rq1$cptac, file.path(cache_dir, "real_rq1_cptac.csv"), row.names = FALSE)
write.csv(mock_rq1, file.path(cache_dir, "mock_rq1.csv"), row.names = FALSE)

write.csv(data.frame(
  dataset    = c("pe", "cptac", "mock"),
  n_tested   = c(length(pe_is_ecoli), length(cptac_is_ups), nrow(mock_cnt$Y)),
  n_positive = c(sum(pe_is_ecoli), sum(cptac_is_ups), 0L),
  n_splits   = c(NA, NA, length(mock_designs))
), file.path(cache_dir, "real_data_truth.csv"), row.names = FALSE)
