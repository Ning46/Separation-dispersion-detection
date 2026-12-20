# Prepare the inputs, run the three analyses and validate the results.
source("data.R")         # Prepare pe, CPTAC and mock data.
source("RQ1/tests.R")    # Compare methods for separation.
source("RQ1/report_extras.R") # Toy profile intervals and separation shares.
source("RQ2/run_all.R")  # Investigate dispersion and test calibration.
source("RQ3/RQ3.R")      # Compare binomial methods with edgeR.
source("validate.R")     # Check model fits and agreement across analyses.

