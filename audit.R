# 1. Load the tables used by report.qmd and validate.R 

rq1_dir <- "results/RQ1"
rq2_dir <- "results/RQ2"
rq3_dir <- "results/RQ3"

# Supply the file name without the .csv extension.
read1 <- function(filename) {
  read.csv(file.path(rq1_dir, paste0(filename, ".csv")), stringsAsFactors = FALSE)
}

read2 <- function(filename) {
  read.csv(file.path(rq2_dir, paste0(filename, ".csv")), stringsAsFactors = FALSE)
}

read3 <- function(filename) {
  read.csv(file.path(rq3_dir, paste0(filename, ".csv")), stringsAsFactors = FALSE)
}

package_versions <- read.csv("results/versions.csv") # different package might get different results
versions <- setNames(package_versions$version, package_versions$package)

# RQ1
truth <- read1("real_data_truth")
q1 <- read1("sim_summary")

# RQ2
design <- read2("design")
pe_diag <- read2("pe_diagnostics")
mechanism <- read2("mechanism")
real_res <- read2("real_results")
simulation <- read2("simulation")
strata <- read2("strata")
null_hist <- read2("null_histogram")
pilot <- read2("pilot")
checks <- read2("checks_RQ2")

# RQ3
q3 <- read3("sim_rq3_summary")
mock3 <- read3("mock_runs")

# 2. Check simulation results

# RQ1 has 6 settings and 9 methods.
stopifnot(nrow(q1) == 6 * 9)
stopifnot(all(q1$failed == 0))

# RQ2 has 7 scenarios, 8 methods and 150 replicates per scenario.
stopifnot(nrow(simulation) == 7 * 8)
stopifnot(!anyDuplicated(simulation[c("scenario", "method")]))
stopifnot(all(simulation$runs == 150))
stopifnot(all(simulation$fail == 0))
stopifnot(nrow(strata) == 7 * 8 * 10)
stopifnot(nrow(pilot) == 10 * 500)

# checks$p stores the maximum absolute difference from reference p-values.
stopifnot(max(checks$p) < 1e-4)

# RQ3 includes D and F with both directional and balanced effects.
stopifnot(nrow(q3) == 4 * 12)
stopifnot(!anyDuplicated(q3[c("setting", "method")]))
stopifnot(all(q3$ok == 20))
stopifnot(all(q3$failed == 0))

# 3. Check spike-in and mock result counts 

# The third row of the RQ1 summary describes the mock dataset.
stopifnot(truth$n_splits[3] == 30)

# Each RQ2 method has two spike-in comparisons and 30 mock splits.
stopifnot(nrow(real_res) == 8 * (2 + 30))
stopifnot(all(real_res$fail == 0))
stopifnot(!anyDuplicated(real_res[c("dataset", "method", "iter")]))
stopifnot(nrow(unique(read2("mock_splits"))) == 30)

stopifnot(nrow(mock3) == 12 * 30)
stopifnot(all(mock3$failed == 0))

# 4. Compare numeric results with a small rounding tolerance

check_equal <- function(left, right) {
  stopifnot(length(left) > 0)
  stopifnot(length(left) == length(right))
  stopifnot(all(abs(left - right) < 1e-9))
}

# 5. Compare spike-in results before filtering 

# RQ1 and RQ3 use the same names for these five counts.
check_rq1_spike <- function(rq1_rows, rq3_rows) {
  metrics <- c("n_tested", "raw05_pos", "raw05_neg", "BH05_pos", "BH05_neg")
  check_equal(unlist(rq1_rows[metrics]), unlist(rq3_rows[metrics]))
}

# RQ2 uses shorter names. Match each metric to its RQ3 counterpart.
check_rq2_spike <- function(rq2_rows, rq3_rows) {
  check_equal(rq2_rows$n,     rq3_rows$n_tested)
  check_equal(rq2_rows$npos,  rq3_rows$n_pos)
  check_equal(rq2_rows$BHpos, rq3_rows$BH05_pos)
  check_equal(rq2_rows$BHneg, rq3_rows$BH05_neg)
  check_equal(rq2_rows$neg5,  rq3_rows$fp_rate_neg)
}

for (dataset in c("pe", "cptac")) {
  rq1_results <- read1(paste0("real_rq1_", dataset))
  rq2_results <- real_res[real_res$dataset == toupper(dataset), ]
  rq3_results <- read3(paste0("real_rq3_", dataset))

  stopifnot(all(rq1_results$failed == 0))
  stopifnot(all(rq3_results$failed == 0))

  # The same baseline has three different method labels.
  rq3_baseline <- rq3_results[rq3_results$method == "baseline_all", ]
  check_rq1_spike(rq1_results[rq1_results$method == "pc0.1_wald", ], rq3_baseline)
  check_rq2_spike(rq2_results[rq2_results$method == "DB", ], rq3_baseline)

  # Firth is shared by RQ1 and RQ3.
  check_rq1_spike(
    rq1_results[rq1_results$method == "firth_qplr", ],
    rq3_results[rq3_results$method == "firth_qplr_all", ]
  )

  # Clean is shared by RQ2 and RQ3.
  check_rq2_spike(
    rq2_results[rq2_results$method == "Clean", ],
    rq3_results[rq3_results$method == "Clean_all", ]
  )
}

# 6. Compare the original D and F simulations shared by RQ1 and RQ3 

check_simulation <- function(rq1_rows, rq3_rows) {
  metrics <- c("type1_05", "type1_01", "FDP", "pow_mod", "pow_onoff")
  check_equal(unlist(rq1_rows[metrics]), unlist(rq3_rows[metrics]))
}

for (setting in c("D", "F")) {
  rq1_sim <- q1[q1$setting == setting, ]
  rq3_sim <- q3[q3$setting == setting, ]

  check_simulation(
    rq1_sim[rq1_sim$method == "pc0.1_wald", ],
    rq3_sim[rq3_sim$method == "baseline_all", ]
  )
  check_simulation(
    rq1_sim[rq1_sim$method == "firth_qplr", ],
    rq3_sim[rq3_sim$method == "firth_qplr_all", ]
  )
}

# 7. Compare mock results 

# RQ2 and RQ3 report each split separately. All mock proteins are null.
check_mock_splits <- function(rq2_rows, rq3_rows) {
  check_equal(rq2_rows$iter, rq3_rows$iter)
  check_equal(rq2_rows$neg5, rq3_rows$fp_rate_neg)
  check_equal(rq2_rows$BH, rq3_rows$BH05_neg)
}

rq2_mock <- real_res[real_res$dataset == "Mock", ]
rq2_mock_baseline <- rq2_mock[rq2_mock$method == "DB", ]
check_mock_splits(rq2_mock_baseline, mock3[mock3$method == "baseline_all", ])
check_mock_splits(
  rq2_mock[rq2_mock$method == "Clean", ],
  mock3[mock3$method == "Clean_all", ]
)

# RQ1 reports averages across the 30 splits for the baseline.
rq1_mock <- read1("mock_rq1")
rq1_mock_baseline <- rq1_mock[rq1_mock$method == "pc0.1_wald", ]
check_equal(mean(rq2_mock_baseline$neg5), rq1_mock_baseline$fp_rate_neg)
check_equal(mean(rq2_mock_baseline$BH), rq1_mock_baseline$BH05_neg)
