# Survival Analysis and Predictors of Health Outcomes

This repository is a portfolio survival analysis of time until death. It asks how selected patient characteristics relate to survival, using Kaplan-Meier estimation, log-rank tests, and Cox proportional hazards regression.

The workflow is relevant to epidemiological mortality research of the kind undertaken by the Center for Epidemiological Modelling and Analysis (CEMA), University of Nairobi, including survival analysis and predictive modelling of mortality ([CEMA statistical modelling](https://cema-africa.uonbi.ac.ke/epidemiology-economics/statistical-modelling)). The data analysed here are **not** CEMA data and **not** Kenyan population data.

## Data

The analysis uses the public `lung` teaching dataset from the R `survival` package. The extract contains 228 patients with advanced lung cancer from the North Central Cancer Treatment Group (Loprinzi et al., 1994).

Important coding in the source data:

- `status`: 1 = censored, 2 = dead
- `sex`: 1 = male, 2 = female
- `time`: follow-up time in days
- `ph.ecog`: physician ECOG performance score, from 0 (asymptomatic) to 4 (bedbound)

The analysis event indicator is 1 when `status == 2` and 0 when `status == 1`.

Missing data:

- Follow-up time, vital status, age, and sex are complete.
- Physician ECOG is missing for 1 patient.
- Weight loss is missing for 14 patients.
- Meal calories are missing for 47 patients (20.6%) and are omitted from the primary Cox model.
- The primary Cox model uses 213 complete cases for age, sex, ECOG, and weight loss. No imputation was performed.

## Research questions

How do selected patient characteristics relate to the time until death?

1. How does survival probability change over follow-up time?
2. Do survival patterns differ by sex, ECOG performance status, and age group?
3. Which characteristics are associated with survival time?
4. Does the Cox model satisfy the proportional hazards assumption?

## Methods

- Kaplan-Meier curves, overall and by sex, grouped ECOG status (0, 1, and 2+), and age group (<60, 60-69, >=70 years), with median survival, 95% confidence intervals, and risk tables
- Log-rank tests for differences between groups
- Univariable Cox models and a primary multivariable Cox model specified in advance: age, sex, ECOG group, and weight loss
- Proportional hazards checks with Schoenfeld residuals and `cox.zph`
- Martingale residuals for the functional form of age and weight loss
- Dfbeta screening for influential observations
- Harrell's concordance for discrimination
- A Python `lifelines` replication of the Kaplan-Meier and Cox results

ECOG was used instead of Karnofsky scores in the primary model because the scores measure overlapping aspects of performance status. A sensitivity model replaced ECOG with the physician Karnofsky score. Automated stepwise selection was not used.

## Key findings

These estimates describe the teaching cohort only.

- There were 165 deaths and 63 censored observations.
- Median overall survival was 310 days (95% CI 284-361). Estimated survival was 40.9% at 365 days.
- Median survival was 426 days (345-524) in women and 270 days (210-306) in men. The log-rank test for sex gave p = 0.001.
- Survival was shorter at worse ECOG status. Median survival was 394 days for ECOG 0, 306 days for ECOG 1, and 183 days for ECOG 2+. The log-rank test gave p < 0.001.
- The age-group log-rank test was not statistically significant (p = 0.112).
- In the primary Cox model (n = 213, 151 deaths):
  - Female versus male: HR 0.55 (95% CI 0.39-0.78), p < 0.001
  - ECOG 1 versus ECOG 0: HR 1.58 (1.05-2.38), p = 0.028
  - ECOG 2+ versus ECOG 0: HR 2.77 (1.69-4.53), p < 0.001
  - Age, per 10 years: HR 1.14 (0.95-1.38), p = 0.167
  - Weight loss, per 5 lb: HR 0.96 (0.90-1.02), p = 0.179
- Concordance was 0.647.
- The proportional hazards assumption was supported at the 5% level. The global `cox.zph` p-value was 0.359. The sex term had p = 0.086, so a sex-stratified model was checked and left the ECOG association essentially unchanged.
- The Python replication matched the R median survival and hazard ratios.

![Overall Kaplan-Meier survival curve](outputs/figures/km_overall_clean.png)

![Kaplan-Meier curves by sex](outputs/figures/km_by_sex_clean.png)

![Adjusted hazard ratios from the primary Cox model](outputs/figures/cox_forest_multivariable.png)

The full write-up is in [research_report.pdf](research_report.pdf).

## How to reproduce

Run from the repository root.

R packages are listed in `r_packages.txt` and installed with:

```bash
Rscript packages.R
```

Python packages:

```bash
python3 -m pip install -r requirements.txt
```

Then run the full pipeline:

```bash
bash run_all.sh
```

or:

```bash
make all
```

The R scripts must be run in order:

```bash
Rscript 01_data_preparation.R
Rscript 02_exploratory_analysis.R
Rscript 03_kaplan_meier.R
Rscript 04_cox_regression.R
Rscript 05_model_diagnostics.R
python3 python/06_python_replication.py
Rscript -e "rmarkdown::render('research_report.Rmd', output_file = 'research_report.pdf')"
```

Rendering the PDF requires Pandoc and a LaTeX installation with `pdflatex`.

## Project structure

```text
01_data_preparation.R      Load, code, and audit the lung teaching dataset
02_exploratory_analysis.R  Baseline summaries and exploratory figures
03_kaplan_meier.R          Kaplan-Meier curves, medians, and log-rank tests
04_cox_regression.R        Univariable and multivariable Cox models
05_model_diagnostics.R     Proportional hazards, residuals, influence, concordance
research_report.Rmd        Source for the PDF report
research_report.pdf        Rendered academic report
python/                    lifelines replication script and notebook
R/helpers.R                Shared paths, themes, and checks
data/                      Prepared analysis files and data dictionary
outputs/figures/           Generated figures
outputs/tables/            Generated tables
outputs/models/            Saved model objects used by later scripts
```

## Skills demonstrated

- Survival data preparation, including censoring codes and missing-data documentation
- Kaplan-Meier estimation and log-rank tests
- Cox proportional hazards regression, with hazard ratios and confidence intervals
- Pre-specified multivariable modelling and a sensitivity analysis
- Model diagnostics: Schoenfeld residuals, martingale residuals, dfbeta, and concordance
- Reproducible reporting in R Markdown, with a Python cross-check
- Cautious interpretation: associations in a teaching dataset, not causal effects and not estimates for a Kenyan population
