library("QFeatures")
library("dplyr")
library("msqrob2")
library("edgeR")

source("evaluation.R", local = TRUE)

## 1. Functions
# Remove proteins that are constant (all 0 or all n) or detected in < 2 samples
filter_detection <- function(y, n, min_samples = 2) {
  constant <- rowSums(y) == 0 | rowSums(y == n) == ncol(y)
  !constant & rowSums(y > 0) >= min_samples
}

# edgeR quasi-likelihood fit of all proteins; offset log(n_i) (+ TMM factors).
# est is a log rate ratio (not a log odds ratio).
fit_edger_ql <- function(y, n, X, L = c(0, 1), normalise = c("none", "TMM"),
                         filter_low = FALSE) {
  normalise <- match.arg(normalise)
  Y <- as.matrix(y)
  out <- data.frame(est = rep(NA_real_, nrow(Y)), p = NA_real_, df = NA_real_,
                    disp = NA_real_, kept = TRUE, fit_mode = "not_fitted")
  if (filter_low) out$kept <- filter_detection(Y, n)
  keep <- out$kept
  if (sum(keep) < 2) return(out)
  
  dge <- DGEList(counts = Y[keep, , drop = FALSE])
  if (normalise == "TMM") {
    dge <- normLibSizes(dge, method = "TMM")
    sample_off <- log(dge$samples$lib.size * dge$samples$norm.factors)
    sample_off <- sample_off - mean(sample_off)
  } else {
    sample_off <- rep(0, ncol(Y))
  }
  dge <- scaleOffset(dge, outer(log(n[keep]), sample_off, "+"))
  
  res <- tryCatch({
    ql_fit <- glmQLFit(dge, X)
    tt <- glmQLFTest(ql_fit, contrast = L)$table
    list(est = tt$logFC * log(2), p = tt$PValue,
         df = ql_fit$df.prior + ql_fit$df.residual, disp = ql_fit$var.post)
  }, error = function(e) NULL)
  
  if (is.null(res)) {
    out$fit_mode[keep] <- "failed"
  } else {
    out$est[keep] <- res$est
    out$p[keep] <- res$p
    out$df[keep] <- res$df
    out$disp[keep] <- res$disp
    out$fit_mode[keep] <- "QL"
  }
  out
}

# Baseline and Firth quasi-PLR (RQ1) on a subset of proteins (matched comparison)
baseline_on_subset <- function(y, n, X, keep, L = c(0, 1)) {
  p_base <- p_firth <- rep(NA_real_, nrow(y))
  idx <- which(keep)
  fb <- lapply(idx, function(i) fit_baseline_lr(y[i, ], n[i], X, L, 0.1))
  ff <- lapply(idx, function(i) fit_firth_lr(y[i, ], n[i], X, L))
  p_base[idx] <- test_contrast(fb, L)$p
  p_firth[idx] <- test_lr(ff, moderate = TRUE)$p
  list(baseline = p_base, firth_qplr = p_firth)
}

# All RQ3 methods on one dataset
run_rq3_methods <- function(y, n, X, L = c(0, 1)) {
  keep_f <- filter_detection(y, n)
  all <- baseline_on_subset(y, n, X, rep(TRUE, nrow(y)), L)
  sub <- baseline_on_subset(y, n, X, keep_f, L)
  p <- list(
    baseline_all    = all$baseline,
    firth_qplr_all  = all$firth_qplr,
    edgeR_none      = fit_edger_ql(y, n, X, L, normalise = "none")$p,
    edgeR_TMM       = fit_edger_ql(y, n, X, L, normalise = "TMM")$p,
    baseline_filt   = sub$baseline,
    firth_qplr_filt = sub$firth_qplr,
    edgeR_TMM_filt  = fit_edger_ql(y, n, X, L, normalise = "TMM", filter_low = TRUE)$p)
  do.call(rbind, lapply(names(p), function(m) data.frame(
    protein = seq_len(nrow(y)), method = m, p = p[[m]], kept = keep_f)))
}

# Simulation on the same datasets as RQ1
run_rq3_setting <- function(nPerGroup, sdPep, sdSample, R = 20, seed = 1,
                            cores = getOption("rq1.cores", 1L)) {
  out <- run_parallel(seq_len(R), function(r) {
    ds <- sim_one(nPerGroup, sdPep, sdSample, seed, r)
    res <- run_rq3_methods(ds$sim$y, ds$sim$n, ds$X)
    cbind(rep = r, res, type = ds$prot$type[res$protein],
          npep = ds$prot$npep[res$protein])
  }, cores = cores)
  do.call(rbind, out)
}

# Type I error, FDP and power per method
summarise_rq3 <- function(res) {
  do.call(rbind, lapply(split(res, res$method), function(d) {
    pr <- do.call(rbind, lapply(split(d, d$rep), function(dr) {
      simulation_metrics(evaluate_tests(dr$p), dr$type == "null",
                         dr$type == "moderate", dr$type == "onoff")
    }))
    null <- d$type == "null" & is.finite(d$p)
    data.frame(method = d$method[1],
               proteins_tested = mean(tapply(is.finite(d$p), d$rep, sum)),
               type1_05 = mean(d$p[null] <= 0.05), type1_01 = mean(d$p[null] <= 0.01),
               FDP = mean(pr[, "fdp"]), pow_mod = mean(pr[, "modAll"]),
               pow_onoff = mean(pr[, "swAll"]))
  }))
}

# Real data: significant spike-in / background proteins per method
summarise_rq3_real <- function(res, truth) {
  res$at_bound <- NA
  res$sep <- NA
  summarise_real(res, truth)[, c("method", "n_tested", "raw05_pos", "raw05_neg",
                                 "BH05_pos", "BH05_neg", "fp_rate_neg")]
}

# Cache, as cached() in tests.R, in results/RQ3
rq3_cache_dir <- file.path("results", "RQ3")
dir.create(rq3_cache_dir, showWarnings = FALSE, recursive = TRUE)
rq3_code_files <- Filter(file.exists, c("evaluation.R", "RQ1/tests.R", "RQ3/RQ3.R"))
rq3_cached <- function(name, deps, expr) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeBin(serialize(list(deps, unname(tools::md5sum(rq3_code_files))), NULL, version = 2), tmp)
  key <- unname(tools::md5sum(tmp))
  path <- file.path(rq3_cache_dir, paste0(name, ".rds"))
  if (use_cache && file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key)) return(saved$value)
  }
  value <- expr
  saveRDS(list(key = key, value = value), path)
  value
}

## 2. Try out on the toy protein (0/10 vs 10/10)
# Toy protein added to one simulated dataset (edgeR needs many proteins)
toy_ds <- sim_one(3, 1, 0.5, seed = 4, r = 1)
toy_y <- rbind(toy = c(0, 0, 0, 10, 10, 10), toy_ds$sim$y)
toy_n <- c(10, toy_ds$sim$n)
toy_rq3 <- rbind(
  edgeR_none = fit_edger_ql(toy_y, toy_n, toy_ds$X, normalise = "none")[1, c("est", "p", "disp")],
  edgeR_TMM  = fit_edger_ql(toy_y, toy_n, toy_ds$X, normalise = "TMM")[1, c("est", "p", "disp")])


## 3. Simulation: settings D (3 vs 3) and F (10 vs 10) of RQ1, same datasets
rq3_settings <- sim_settings[sim_settings$setting %in% c("D", "F"), ]
sim_rq3 <- rq3_cached("sim_rq3", deps = list(rq3_settings, sim_R), {
  do.call(rbind, lapply(seq_len(nrow(rq3_settings)), function(k) {
    s <- rq3_settings[k, ]
    cbind(setting = s$setting,
          run_rq3_setting(s$nPerGroup, s$sdPep, s$sdSample, R = sim_R,
                          seed = match(s$setting, sim_settings$setting)))
  }))
})
sim_rq3_summary <- do.call(rbind, lapply(split(sim_rq3, sim_rq3$setting), function(d) {
  cbind(setting = d$setting[1], summarise_rq3(d))
}))
rownames(sim_rq3_summary) <- NULL


## 4. Real data: pe (a vs e), CPTAC (6A vs 6B), cancer mock (same as RQ1)
real_rq3 <- rq3_cached("real_rq3", deps = list(Y_pe_ae, npep_pe, X_pe, cptac_cnt,
                                               X_cptac, mock_cnt, mock_designs), {
                                                 list(
                                                   pe = summarise_rq3_real(run_rq3_methods(Y_pe_ae, npep_pe, X_pe), pe_is_ecoli),
                                                   cptac = summarise_rq3_real(run_rq3_methods(cptac_cnt$Y, cptac_cnt$n, X_cptac), cptac_is_ups),
                                                   mock = lapply(mock_designs, function(Xs) {
                                                     summarise_rq3_real(run_rq3_methods(mock_cnt$Y, mock_cnt$n, Xs),
                                                                        rep(FALSE, nrow(mock_cnt$Y)))
                                                   })
                                                 )
                                               })
# Mock: average over the random splits
mock_rq3 <- aggregate(cbind(raw05_neg, BH05_neg, fp_rate_neg) ~ method,
                      do.call(rbind, real_rq3$mock), mean)

## Export. Flat CSV summaries for report.qmd 
write.csv(sim_rq3_summary, file.path(rq3_cache_dir, "sim_rq3_summary.csv"), row.names = FALSE)
write.csv(real_rq3$pe, file.path(rq3_cache_dir, "real_rq3_pe.csv"), row.names = FALSE)
write.csv(real_rq3$cptac, file.path(rq3_cache_dir, "real_rq3_cptac.csv"), row.names = FALSE)
write.csv(mock_rq3, file.path(rq3_cache_dir, "mock_rq3.csv"), row.names = FALSE)

# Results and interpretation: report, Section 5.2.
