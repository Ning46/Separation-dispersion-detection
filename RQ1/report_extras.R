# Three small tables for report.qmd that RQ1/tests.R does not export.
# Kept separate so that tests.R and its cached results stay unchanged.
# Run from the project root after RQ1/tests.R (run_all.R does this).

# 1. Wald and profile penalised-likelihood intervals from logistf for the
#    completely separated toy protein (0/10 vs 10/10 in 3 vs 3).
#    Unit dispersion, no moderation: does not depend on the limma version.
source("RQ1/fit_baselines.R")

X <- model.matrix(~ factor(rep(c("A", "B"), each = 3)))
f <- fit_firth_logistf(c(0, 0, 0, 10, 10, 10), 10, X)
est <- unname(f$coef[2])
se <- sqrt(f$vcov[2, 2])

ci <- data.frame(
  Interval = c("Wald (logistf covariance)", "Profile penalised likelihood"),
  Estimate = est,
  Lower = c(est - qnorm(0.975) * se, unname(f$ci_lower[2])),
  Upper = c(est + qnorm(0.975) * se, unname(f$ci_upper[2])),
  p = c(2 * pnorm(-abs(est / se)), unname(f$plrt_p[2]))
)
dir.create("results/RQ1", showWarnings = FALSE, recursive = TRUE)
write.csv(ci, "results/RQ1/toy_profile_ci.csv", row.names = FALSE)

# 2. Share of proteins with complete or quasi-separation, by effect class, in
#    setting D (read from the saved RQ1 simulation; separation is a property of
#    the counts, so it does not depend on the method or the limma version).
sim <- readRDS("results/RQ1/sim_rq1.rds")$value
d <- sim[sim$setting == "D" & sim$method == "pc0.1_wald", ]
write.csv(data.frame(type = names(tapply(d$sep, d$type, mean)),
                     sep = as.numeric(tapply(d$sep, d$type, mean))),
          "results/RQ1/sep_by_class.csv", row.names = FALSE)

# 3. Null p-value histogram in setting D for five methods (20 bins of 0.05),
#    plus the share of null p-values equal to one. Unlike 1 and 2, these
#    p-values pass through the empirical Bayes moderation, so they depend on
#    the limma version like the rest of the RQ1 results.
methods <- c("pc0.1_wald", "pc0.1_qlr", "firth_wald", "firth_qplr", "firth_plr1")
upper <- seq(0.05, 1, by = 0.05)
nul <- sim[sim$setting == "D" & sim$type == "null", ]
hist_d <- do.call(rbind, lapply(methods, function(m) {
  p <- nul$p[nul$method == m]
  bin <- pmin(pmax(ceiling(p / 0.05), 1), 20)
  data.frame(method = m, upper = upper,
             mass = tabulate(bin, nbins = 20) / length(p),
             share_one = mean(p >= 1 - 1e-12))
}))
write.csv(hist_d, "results/RQ1/null_p_D.csv", row.names = FALSE)
