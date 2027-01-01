# 01_data_preparation.R
# Prepare the NCCTG lung cancer teaching dataset for survival analysis.
#
# Source: survival::lung (Loprinzi et al., 1994). This is a public teaching
# dataset distributed with R's survival package. It is not Kenyan population
# data and is not drawn from a CEMA study.
#
# Run from the repository root:
#   Rscript 01_data_preparation.R

source("R/helpers.R")
require_packages(c("survival", "dplyr", "readr", "tidyr"))
ensure_output_dirs()

message("Loading survival::lung ...")
# In some builds of the survival package, including the Ubuntu package,
# the NCCTG lung data are stored in the 'cancer' data file. Loading that
# file places the object named lung in the environment. library(survival)
# also lazy-loads lung.
utils::data("cancer", package = "survival", envir = environment())
if (!exists("lung", inherits = FALSE)) {
  lung <- tryCatch(
    get("lung", envir = as.environment("package:survival")),
    error = function(e) NULL
  )
}
if (!exists("lung", inherits = FALSE) || is.null(lung)) {
  stop("The lung dataset could not be loaded from the survival package.", call. = FALSE)
}

raw <- lung |>
  dplyr::mutate(patient_id = dplyr::row_number(), .before = 1)

# ---------------------------------------------------------------------------
# Variable dictionary and original coding
# ---------------------------------------------------------------------------
# inst      Institution code
# time      Survival time in days
# status    Censoring status: 1 = censored, 2 = dead
# age       Age in years
# sex       1 = male, 2 = female
# ph.ecog   ECOG performance score rated by the physician
#           0 = asymptomatic
#           1 = symptomatic but completely ambulatory
#           2 = in bed <50% of the day
#           3 = in bed >50% of the day but not bedbound
#           4 = bedbound
# ph.karno  Karnofsky performance score rated by the physician (0-100; higher = better)
# pat.karno Karnofsky performance score rated by the patient (0-100; higher = better)
# meal.cal  Calories consumed at meals
# wt.loss   Weight loss in the last six months (pounds)

dictionary <- tibble::tribble(
  ~variable,   ~description,                                                                 ~original_coding,
  "patient_id", "Row identifier added for this analysis",                                      "1 to n",
  "inst",       "Institution code",                                                           "Numeric institution identifier",
  "time",       "Follow-up time in days",                                                     "Days from study entry to death or censoring",
  "status",     "Vital status at last follow-up",                                             "1 = censored; 2 = dead",
  "event",      "Analysis event indicator derived from status",                               "1 = dead; 0 = censored",
  "age",        "Age in years",                                                               "Years",
  "age_group",  "Age category used for stratified Kaplan-Meier curves",                       "<60 years; 60-69 years; >=70 years",
  "sex",        "Sex recorded in the source data",                                            "1 = male; 2 = female",
  "sex_label",  "Sex label used in tables and figures",                                       "Male; Female",
  "ph.ecog",    "Physician-rated ECOG performance score",                                     "0 to 4; higher = worse function",
  "ecog_group", "ECOG grouped for analysis because scores 3 and 4 are rare",                  "ECOG 0; ECOG 1; ECOG 2+",
  "ph.karno",   "Physician-rated Karnofsky performance score",                                "0-100; higher = better function",
  "pat.karno",  "Patient-rated Karnofsky performance score",                                  "0-100; higher = better function",
  "meal.cal",   "Calories consumed at meals",                                                 "Calories",
  "wt.loss",    "Weight loss in the last six months",                                         "Pounds"
)

readr::write_csv(dictionary, file.path(paths$data, "data_dictionary.csv"))
readr::write_csv(raw, file.path(paths$data, "lung_raw.csv"))

# ---------------------------------------------------------------------------
# Missing-data audit
# ---------------------------------------------------------------------------
missing_audit <- tibble::tibble(
  variable = names(raw),
  n_missing = vapply(raw, function(x) sum(is.na(x)), integer(1)),
  pct_missing = round(100 * n_missing / nrow(raw), 1),
  n_observed = nrow(raw) - n_missing
)

readr::write_csv(missing_audit, file.path(paths$tables, "missing_data_audit.csv"))

message("Missing values by variable:")
print(missing_audit)

# Outcome fields must be complete. The teaching extract has no missing time or status.
stopifnot(all(!is.na(raw$time)), all(!is.na(raw$status)), all(raw$status %in% c(1, 2)))

# ---------------------------------------------------------------------------
# Analysis coding
# ---------------------------------------------------------------------------
# Missing-data handling:
# - time and status are required and complete.
# - Kaplan-Meier curves by sex use all patients (sex is complete).
# - Kaplan-Meier curves by ECOG exclude the single patient with missing ph.ecog.
# - Kaplan-Meier curves by age group use all patients (age is complete).
# - The primary Cox model uses complete cases for age, sex, ph.ecog, and wt.loss.
#   These predictors have limited missingness (ph.ecog: 1; wt.loss: 14).
# - meal.cal is described but excluded from the primary model because 47/228
#   values (20.6%) are missing.
# - ph.karno and pat.karno are examined in univariable models on available cases
#   and are not entered together with ph.ecog, because the three scores measure
#   overlapping aspects of performance status.
# - Institution is retained in the prepared file but is not a patient
#   characteristic of interest for the research question.

analysis <- raw |>
  dplyr::mutate(
    event = event_from_status(status),
    status_label = factor(
      status,
      levels = c(1, 2),
      labels = c("Censored", "Dead")
    ),
    sex_label = factor(
      sex,
      levels = c(1, 2),
      labels = c("Male", "Female")
    ),
    age_group = cut(
      age,
      breaks = c(-Inf, 59, 69, Inf),
      labels = c("<60 years", "60-69 years", ">=70 years"),
      right = TRUE
    ),
    ecog_group = dplyr::case_when(
      is.na(ph.ecog) ~ NA_character_,
      ph.ecog == 0 ~ "ECOG 0",
      ph.ecog == 1 ~ "ECOG 1",
      ph.ecog >= 2 ~ "ECOG 2+",
      TRUE ~ NA_character_
    ),
    ecog_group = factor(ecog_group, levels = c("ECOG 0", "ECOG 1", "ECOG 2+")),
    ecog_label = factor(
      ph.ecog,
      levels = 0:4,
      labels = c(
        "0 Asymptomatic",
        "1 Ambulatory",
        "2 In bed <50%",
        "3 In bed >50%",
        "4 Bedbound"
      )
    ),
    # Indicators used by the Python replication and by complete-case flags.
    complete_km_ecog = !is.na(ph.ecog),
    complete_primary_cox = !is.na(age) & !is.na(sex) & !is.na(ph.ecog) & !is.na(wt.loss),
    complete_karno_md = !is.na(ph.karno),
    complete_karno_pt = !is.na(pat.karno),
    complete_meal = !is.na(meal.cal)
  )

# Primary Cox analysis set.
cox_primary <- analysis |>
  dplyr::filter(complete_primary_cox)

cohort_flow <- tibble::tibble(
  step = c(
    "Patients in survival::lung",
    "Complete follow-up time and vital status",
    "Sex recorded (Kaplan-Meier by sex)",
    "ECOG recorded (Kaplan-Meier by ECOG)",
    "Age recorded (Kaplan-Meier by age group)",
    "Complete cases for primary Cox model (age, sex, ECOG, weight loss)"
  ),
  n = c(
    nrow(analysis),
    sum(!is.na(analysis$time) & !is.na(analysis$status)),
    sum(!is.na(analysis$sex)),
    sum(analysis$complete_km_ecog),
    sum(!is.na(analysis$age)),
    nrow(cox_primary)
  ),
  n_deaths = c(
    sum(analysis$event == 1),
    sum(analysis$event == 1),
    sum(analysis$event == 1 & !is.na(analysis$sex)),
    sum(analysis$event == 1 & analysis$complete_km_ecog),
    sum(analysis$event == 1 & !is.na(analysis$age)),
    sum(cox_primary$event == 1)
  )
)

readr::write_csv(analysis, file.path(paths$data, "lung_analysis.csv"))
readr::write_csv(cox_primary, file.path(paths$data, "lung_cox_primary.csv"))
saveRDS(analysis, file.path(paths$data, "lung_analysis.rds"))
saveRDS(cox_primary, file.path(paths$data, "lung_cox_primary.rds"))
readr::write_csv(cohort_flow, file.path(paths$tables, "cohort_flow.csv"))

# Short preparation summary used by later scripts and the report.
prep_summary <- list(
  n_raw = nrow(analysis),
  n_deaths = sum(analysis$event == 1),
  n_censored = sum(analysis$event == 0),
  n_male = sum(analysis$sex == 1),
  n_female = sum(analysis$sex == 2),
  n_cox_primary = nrow(cox_primary),
  n_cox_deaths = sum(cox_primary$event == 1),
  median_followup_days = stats::median(analysis$time),
  max_followup_days = max(analysis$time),
  missing = missing_audit
)
saveRDS(prep_summary, file.path(paths$models, "prep_summary.rds"))

message("Prepared analysis file: ", nrow(analysis), " patients, ",
        sum(analysis$event == 1), " deaths, ",
        sum(analysis$event == 0), " censored.")
message("Primary Cox complete-case set: ", nrow(cox_primary), " patients, ",
        sum(cox_primary$event == 1), " deaths.")
message("01_data_preparation.R complete.")
