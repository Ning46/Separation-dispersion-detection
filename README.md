# statistical-genomics-proteomics

Course project on differential abundance analysis for proteomics data. The project is organised around three research questions:

- **RQ1** — See `RQ1/`.
- **RQ2** — See `RQ2/`.
- **RQ3** — not started yet. 

## Root-level files

| File | Purpose |
|---|---|
| `statistical-genomics.Rproj` | RStudio project file; opening it sets the working directory to the repository root automatically |
| `data.R` | Rebuilds the three shared data objects from the raw DDA peptide tables in `data/` and msqrob2's built-in `pe` dataset, saving them as `results/cptac.rds`, `results/mock.rds`, `results/pe.rds` for use by both RQ1 and RQ2 |
| `evaluation.R` | Statistical evaluation functions shared by RQ1 and RQ2: `fit_baseline` (course baseline binomial fitter), `moderate_dispersion` (empirical Bayes dispersion moderation across proteins), `wald_results`/`test_contrast` (Wald test assembly), `evaluate_tests`/`simulation_metrics` (type I error, power, FDP summaries) |
| `report.qmd` | Quarto source of the final report; reads the summary tables in `results/` and renders the report text and figures |
| `render.R` | Fallback renderer for `report.qmd` on Windows machines where Quarto cannot find TeX Live (knits to markdown, then runs pandoc + xelatex manually) |
| `style.tex` | LaTeX style/header file included by pandoc when rendering the report |
| `report.tex` / `report.log` / `report_files/` | Intermediate artifacts from rendering (LaTeX source, xelatex compile log, Quarto media cache); `report.pdf` also lands here once a render succeeds |

## Folders

| Folder | Purpose |
|---|---|
| `data/` | Raw input data: `peptides.txt` (CPTAC DDA peptide table) and `peptides9vs9.txt` (mock/OR DDA peptide table), read by `data.R` |
| `RQ1/` | **RQ1.**  `models.R`: Covers toy-dataset separation scenarios, comparisons across BayesGlm/Firth fitting approaches, parameterisation-invariance checks, and simulation and pe/mock real-data checks. |
| `RQ2/` | **RQ2.** The main analysis pipeline behind the final report: `models.R` (shared fitting library — data collapsing, simulation, exact two-group fits, empirical Bayes testing, an 8-way comparison pipeline), `checks.R` (dispersion diagnostics), `simulate.R` (runs the simulation study), `summarize.R` (summarises simulation results), `real.R` (CPTAC/pe/mock real-data analysis), `peptide.R` (peptide-level pilot extension), `species.R` (optional: looks up UniProt species labels for pe proteins), `run_all.R` (entry point orchestrating the steps above in order) |
| `RQ3/` | **RQ3.** Empty for now |
| `results/` | All generated intermediate and final data tables (csv) and cached R objects (rds), written by `data.R`, `RQ1/models.R` and `RQ2/*.R`; `report.qmd` reads from here for its tables and figures |
| `figures/` | Plot PDFs generated automatically when rendering `report.qmd` (one per figure-producing code chunk) |
