# Run the RQ2 analysis in order. No internet connection is needed. 这里可以删掉的，等你运行完之后
for(pkg in c("limma","statmod")) if(!requireNamespace(pkg,quietly=TRUE)) stop("Install ",pkg)
if(!"legacy"%in%names(formals(limma::squeezeVar))) warning(
  "limma lacks the 'legacy' argument for squeezeVar() (needs limma >= 3.64.0, ",
  "Bioconductor >= 3.21, R >= 4.5). Falling back to this limma version's own ",
  "default dispersion-moderation behaviour; results may differ slightly from ",
  "a run with the newer estimator. Update limma via BiocManager when possible.")

source("RQ2/checks.R")    # 1. dispersion diagnostics and model validation
source("RQ2/simulate.R")  # 2. simulated-data analysis
source("RQ2/summarize.R") # 3. summarise simulation results
source("RQ2/real.R")      # 4. real-data analysis
source("RQ2/peptide.R")   # 5. peptide-level pilot extension

# Confirms every scenario/method and every real-data split produced a result row.
print(nrow(read.csv("results/RQ2/simulation.csv")) == 56)
print(nrow(read.csv("results/RQ2/real_results.csv")) == 256)
message("Completed RQ2. Render report.qmd or run source('render.R') for PDF.")
# For the separate RQ1 audit, run source("RQ1/audit.R") and source("RQ1/replay.R") in a new session.
