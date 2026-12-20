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

source("RQ1/design.R")
source("RQ1/two_group.R")
code_files <- c(code_files,"RQ1/two_group.R","RQ1/design.R","RQ2/models.R","comparisons.R")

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

# A single toy protein provides no between-protein EB training set.
toy_wald <- function(fl) wald_results(sapply(fl,function(z) unname(z$coef[2])),
  sqrt(sapply(fl,function(z) z$vcov[2,2])),Inf)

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
  
  table_data <- toy_wald(fits_td)[, c("est", "se", "t")]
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

# Fit once per distinct row, preserving within-group counts and the design.
bayes_batch <- function(Y,n,X,scaled) {
  key <- do.call(paste,c(list(n),as.data.frame(Y)))
  idx <- which(!duplicated(key))
  a <- t(vapply(idx,function(i){
    b <- suppressWarnings(arm::bayesglm.fit(X,cbind(Y[i,],n[i]-Y[i,]),
            family=binomial(),scaled=scaled,control=list(maxit=100)))
    stopifnot(b$rank==2, b$qr$pivot[2]==2)
    c(unname(b$coefficients[2]),chol2inv(b$qr$qr,2)[2,2],
      b$deviance/b$df.residual,as.numeric(b$converged))
  },numeric(4)))
  a <- a[match(key,key[idx]),,drop=FALSE]
  test_all(list(est=a[,1],V=a[,2],dev=a[,3],ok=a[,4]==1,
                df=ncol(Y)-2,sep=rep("unspecified",length(n))))
}

run_rq1_methods <- function(Y,n,X) {
  stopifnot(all(X[,1]==1),all(X[,2] %in% 0:1))
  d <- list(Y=Y,n=n,x=as.integer(X[,2]))
  b <- lr_fit(d,FALSE)
  f <- lr_fit(d)
  methods <- list(pc0.01_wald=test_all(rawfit(d,prior=.01)),pc0.1_wald=test_all(b),
    pc0.5_wald=test_all(rawfit(d,prior=.5)),pc0.1_qlr=lr_test(b),
    bayes_wald=bayes_batch(Y,n,X,TRUE),bayes_u_wald=bayes_batch(Y,n,X,FALSE),
    firth_wald=test_all(f),firth_qplr=lr_test(f),firth_plr1=lr_test(f,moderate=FALSE))
  do.call(rbind,lapply(names(methods),function(m){
    a <- methods[[m]]
    data.frame(protein=seq_len(nrow(Y)),method=m,est=a$est,se=a$se,p=a$p,
               at_bound=a$hit,sep=b$sep %in% c("complete","quasi"),flat=b$sep=="flat")
  }))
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
      type1_05 = mean(pr[,"type5"]),
      mcse05 = sd(pr[,"type5"])/sqrt(nrow(pr)),
      type1_01 = mean(pr[,"type1"]),
      mcseFDR = sd(pr[,"fdp"])/sqrt(nrow(pr)),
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

rq1_real <- function(d) {
  a <- run_rq1_methods(d$Y,d$n,model.matrix(~d$x))
  do.call(rbind,lapply(split(a,a$method),function(z)
    data.frame(method=z$method[1],real_summary(z$p,d$truth),
               at_bound=mean(z$at_bound),sep=mean(z$sep))))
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
options(rq1.cores=as.integer(Sys.getenv("RQ_CORES","6")))
sim_rq1 <- cached("sim_rq1", deps = list(sim_settings, sim_R), {
  do.call(rbind, lapply(seq_len(nrow(sim_settings)), function(k) {
    s <- sim_settings[k, ]
    message("Running ",s$setting)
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
inputs <- real_inputs()
pe_is_ecoli <- inputs$pe$truth
cptac_is_ups <- inputs$cptac$truth
real_rq1 <- cached("real_rq1",deps=inputs,{
  list(pe=rq1_real(inputs$pe),cptac=rq1_real(inputs$cptac),
       mock=run_parallel(inputs$mock,rq1_real,cores=getOption("rq1.cores")))
})
mock_rq1 <- mock_summary(real_rq1$mock)

## Export. Flat CSV summaries for report.qmd, so it can read.csv() these
## instead of sourcing this whole script (and its heavy package dependencies)
## on every render. 
write.csv(toy_wald(fits_td),
          file.path(cache_dir, "toy_pseudocount.csv"), row.names = FALSE)
write.csv(toy_wald(fits_td_bayes),
          file.path(cache_dir, "toy_bayes.csv"), row.names = FALSE)
write.csv(toy_wald(fits_td_firth),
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
write.csv(type1_D$by_det,file.path(cache_dir,"type1_by_detection.csv"),row.names=FALSE)
write.csv(est_A, file.path(cache_dir, "est_A.csv"), row.names = FALSE)
write.csv(real_rq1$pe, file.path(cache_dir, "real_rq1_pe.csv"), row.names = FALSE)
write.csv(real_rq1$cptac, file.path(cache_dir, "real_rq1_cptac.csv"), row.names = FALSE)
write.csv(mock_rq1, file.path(cache_dir, "mock_rq1.csv"), row.names = FALSE)

write.csv(data.frame(
  dataset    = c("pe", "cptac", "mock"),
  n_tested   = c(length(pe_is_ecoli), length(cptac_is_ups), length(inputs$mock[[1]]$n)),
  n_positive = c(sum(pe_is_ecoli), sum(cptac_is_ups), 0L),
  n_splits   = c(NA, NA, length(inputs$mock))
), file.path(cache_dir, "real_data_truth.csv"), row.names = FALSE)
