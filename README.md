# Separation and dispersion in peptide detection counts

For each protein, we count how many of its peptides are detected in each sample.
We test whether detection differs between conditions and use simulations,
spike-in datasets and mock comparisons to evaluate three questions.

| Question | What we compare |
|---|---|
| RQ1. How does separation affect inference? | Pseudocount, Bayesian and Firth estimates, with Wald and likelihood ratio tests. |
| RQ2. What drives underdispersion and overdispersion? | Peptide heterogeneity and shared sample effects, then eight approaches to modelling the variance. |
| RQ3. Can RNA-seq methods help? | Binomial methods and edgeR's negative binomial approach on the same datasets, including sensitivity to normalisation, filtering and effect direction. |

## Run the project

Run commands from the project root. In RStudio, open [statistical-genomics.Rproj](statistical-genomics.Rproj) and restart R before running the analysis.

| Goal | RStudio | Terminal |
|---|---|---|
| Read the saved report | Open [report.pdf](report.pdf) | No computation needed |
| Rebuild the PDF from saved results | Open [report.qmd](report.qmd) and click **Render** | `quarto render report.qmd --to pdf` |
| Run all analyses and validation | `source("run_all.R")` | `Rscript --vanilla run_all.R` |
| Check saved tables without refitting models | `source("audit.R")` | `Rscript --vanilla audit.R` |

**To reproduce the report from the inputs**, run the full analysis first.
Wait for `All consistency checks passed.` and then render the PDF.
The analysis updates files in `results/`. Rendering replaces `report.pdf`.
Save copies first if you want to compare runs.

### Requirements and inputs

- The recorded analysis used R 4.4.1. See [versions.csv](results/versions.csv) for the recorded package versions. The analysis uses QFeatures, msqrob2, limma, edgeR, arm, brglm2, logistf, statmod and MASS.
- [data.R](data.R) reads CPTAC from `data/peptides.txt`, the mock dataset from `data/peptides9vs9.txt` and the `pe` object from msqrob2.
- **Keep [results/RQ2/species.csv](results/RQ2/species.csv) when cleaning results.** RQ1 needs this protein-to-species mapping before RQ2 runs. The full analysis uses the local copy. If it is missing, follow the [RQ2 recovery instructions](RQ2/README.md#shared-models-and-optional-lookup) before starting.

## Execution order

The root [run_all.R](run_all.R) calls the following scripts with `source()` in one R session.
The similarly named [RQ2/run_all.R](RQ2/run_all.R) runs only the third step.

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | [data.R](data.R) | Prepare peptide detection matrices and protein counts for all three datasets. | [results/inputs/](results/inputs/) |
| 2 | [RQ1/tests.R](RQ1/tests.R) | Run separation examples, simulations A-F, spike-in comparisons and 30 mock splits. | [results/RQ1/](results/RQ1/) |
| 3 | [RQ2/run_all.R](RQ2/run_all.R) | Check dispersion, run seven scenarios with 150 replicates each, analyse real data and run the peptide-level pilot. | [results/RQ2/](results/RQ2/) |
| 4 | [RQ3/RQ3.R](RQ3/RQ3.R) | Reuse settings D and F, repeat with balanced effect directions and compare methods on real data. | [results/RQ3/](results/RQ3/) |
| 5 | [validate.R](validate.R) | Load `RQ1/two_group.R`, `RQ1/fit_baselines.R` and `audit.R`. Verify GLM and Firth fits, handling of failed tests and consistency across analyses. | [validation.csv](results/validation.csv) and [versions.csv](results/versions.csv) |

## Shared code and callers

| File | Responsibility | Loaded directly by |
|---|---|---|
| [evaluation.R](evaluation.R) | Reference GLM, empirical Bayes moderation, Wald tests, BH adjustment and performance metrics. | `RQ1/tests.R`, `RQ1/fit_baselines.R`, `RQ2/models.R` |
| [comparisons.R](comparisons.R) | Read prepared inputs and species labels. Define the pe contrast (e minus a), CPTAC contrast (6B minus 6A) and the same 30 mock splits for all analyses. | `RQ1/two_group.R`, `RQ2/real.R` |
| [audit.R](audit.R) | Load saved tables and versions. Check row counts, failures, duplicate keys and agreement between shared methods. | `validate.R`, `report.qmd` |
| [report.qmd](report.qmd) | Combine the text, saved results, figures and tables into [report.pdf](report.pdf). Rendering runs the audit but skips the additional model checks in `validate.R`. | Quarto |

RQ1 and RQ3 share [design.R](RQ1/design.R) and [two_group.R](RQ1/two_group.R).
The latter loads [RQ2/models.R](RQ2/models.R) and [comparisons.R](comparisons.R).
Changes to these shared files can affect all three research questions.

