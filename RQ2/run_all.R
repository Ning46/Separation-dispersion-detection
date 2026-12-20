source("RQ2/checks.R")    # 1. dispersion diagnostics and model validation
source("RQ2/simulate.R")  # 2. simulated-data analysis
source("RQ2/summarize.R") # 3. summarise simulation results
source("RQ2/real.R")      # 4. real-data analysis
source("RQ2/peptide.R")   # 5. peptide-level pilot extension

# Check the number of summary rows. Each method contributes one row
# per simulation scenario, spike-in comparison or mock split.
simulation_results <- read.csv("results/RQ2/simulation.csv")
real_results <- read.csv("results/RQ2/real_results.csv")

n_methods <- 8
n_scenarios <- 7
n_spike_in_comparisons <- 2  # pe and CPTAC
n_mock_splits <- 30

# Expected rows: 8 x 7 = 56 and 8 x (2 + 30) = 256.
stopifnot(nrow(simulation_results) == n_methods * n_scenarios)
stopifnot(nrow(real_results) == n_methods * (n_spike_in_comparisons + n_mock_splits))
