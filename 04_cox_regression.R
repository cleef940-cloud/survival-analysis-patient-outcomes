# 04_cox_regression.R
# Univariable and multivariable Cox proportional hazards models.
#
# Primary multivariable model (specified from clinical considerations, not
# from automated stepwise selection):
#   Surv(time, event) ~ age + sex_label + ecog_group + wt.loss
#
# Justification:
# - Age, sex, performance status, and weight loss are established prognostic
#   factors in advanced lung cancer and match the patient characteristics
#   named in the research question.
# - ECOG is grouped as 0, 1, and 2+ because scores of 3 are rare.
# - Physician Karnofsky, patient Karnofsky, and ECOG measure overlapping
#   function, so only ECOG enters the primary model. Karnofsky scores are
#   reported as univariable associations and in a sensitivity model.
# - Meal calories are omitted from the primary model because about one fifth
#   of values are missing.
# - Institution is not a patient characteristic and is not modelled.
# - Complete-case analysis is used for the primary model.
#
# Run from the repository root after 01_data_preparation.R:
#   Rscript 04_cox_regression.R

source("R/helpers.R")
require_packages(c("survival", "broom", "dplyr", "ggplot2", "readr", "survminer"))
ensure_output_dirs()

analysis_path <- file.path(paths$data, "lung_analysis.rds")
cox_path <- file.path(paths$data, "lung_cox_primary.rds")
if (!file.exists(analysis_path) || !file.exists(cox_path)) {
  stop("Run 01_data_preparation.R before 04_cox_regression.R.", call. = FALSE)
}

dat <- readRDS(analysis_path)
cox_dat <- readRDS(cox_path)

# Reference levels: male sex and ECOG 0.
cox_dat <- cox_dat |>
  dplyr::mutate(
    sex_label = stats::relevel(sex_label, ref = "Male"),
    ecog_group = stats::relevel(ecog_group, ref = "ECOG 0"),
    age_10 = age / 10,
    wt_loss_5 = wt.loss / 5
  )

# Keep the same coding on the full analysis file for univariable models.
dat <- dat |>
  dplyr::mutate(
    sex_label = stats::relevel(factor(sex_label), ref = "Male"),
    ecog_group = stats::relevel(factor(ecog_group, levels = c("ECOG 0", "ECOG 1", "ECOG 2+")), ref = "ECOG 0"),
    age_group = factor(age_group, levels = c("<60 years", "60-69 years", ">=70 years")),
    age_10 = age / 10,
    wt_loss_5 = wt.loss / 5,
    karno_md_10 = ph.karno / 10,
    karno_pt_10 = pat.karno / 10,
    meal_100 = meal.cal / 100
  )

tidy_cox <- function(fit, model_name) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
    dplyr::transmute(
      model = model_name,
      term = term,
      hr = estimate,
      conf_low = conf.low,
      conf_high = conf.high,
      p_value = p.value,
      hr_ci = fmt_hr(estimate, conf.low, conf.high),
      p_formatted = fmt_p(p.value)
    )
}

fit_uni <- function(formula, data) {
  survival::coxph(formula, data = data, ties = "efron")
}

# ---------------------------------------------------------------------------
# Univariable Cox models
# Each model uses all patients with the outcome and that covariate observed.
# ---------------------------------------------------------------------------
uni_specs <- list(
  list(name = "Age (per 10 years)", formula = Surv(time, event) ~ age_10, data = dat),
  list(name = "Sex", formula = Surv(time, event) ~ sex_label, data = dat),
  list(name = "Age group", formula = Surv(time, event) ~ age_group, data = dat),
  list(name = "ECOG group", formula = Surv(time, event) ~ ecog_group, data = dplyr::filter(dat, !is.na(ecog_group))),
  list(name = "Physician Karnofsky (per 10 points)", formula = Surv(time, event) ~ karno_md_10, data = dplyr::filter(dat, !is.na(karno_md_10))),
  list(name = "Patient Karnofsky (per 10 points)", formula = Surv(time, event) ~ karno_pt_10, data = dplyr::filter(dat, !is.na(karno_pt_10))),
  list(name = "Weight loss (per 5 lb)", formula = Surv(time, event) ~ wt_loss_5, data = dplyr::filter(dat, !is.na(wt_loss_5))),
  list(name = "Meal calories (per 100 kcal)", formula = Surv(time, event) ~ meal_100, data = dplyr::filter(dat, !is.na(meal_100)))
)

uni_fits <- lapply(uni_specs, function(spec) fit_uni(spec$formula, spec$data))
names(uni_fits) <- vapply(uni_specs, `[[`, character(1), "name")

uni_table <- dplyr::bind_rows(lapply(seq_along(uni_specs), function(i) {
  tidy_cox(uni_fits[[i]], uni_specs[[i]]$name) |>
    dplyr::mutate(
      n = uni_fits[[i]]$n,
      n_events = uni_fits[[i]]$nevent
    )
}))
write_table(uni_table, "cox_univariable.csv")

uni_glance <- dplyr::bind_rows(lapply(seq_along(uni_specs), function(i) {
  g <- broom::glance(uni_fits[[i]])
  tibble::tibble(
    model = uni_specs[[i]]$name,
    n = uni_fits[[i]]$n,
    n_events = uni_fits[[i]]$nevent,
    concordance = g$concordance,
    logtest_p = g$p.value.log,
    aic = stats::AIC(uni_fits[[i]])
  )
}))
write_table(uni_glance, "cox_univariable_glance.csv")

# ---------------------------------------------------------------------------
# Primary multivariable model, fitted on the same complete-case set
# ---------------------------------------------------------------------------
fit_multi <- survival::coxph(
  Surv(time, event) ~ age_10 + sex_label + ecog_group + wt_loss_5,
  data = cox_dat,
  ties = "efron",
  x = TRUE,
  y = TRUE
)

multi_table <- tidy_cox(fit_multi, "Primary multivariable") |>
  dplyr::mutate(n = fit_multi$n, n_events = fit_multi$nevent)
write_table(multi_table, "cox_multivariable.csv")

# Univariable models refitted on the primary complete-case set, so that
# univariable and multivariable hazard ratios are comparable.
uni_cc_specs <- list(
  list(name = "Age (per 10 years)", formula = Surv(time, event) ~ age_10),
  list(name = "Sex", formula = Surv(time, event) ~ sex_label),
  list(name = "ECOG group", formula = Surv(time, event) ~ ecog_group),
  list(name = "Weight loss (per 5 lb)", formula = Surv(time, event) ~ wt_loss_5)
)
uni_cc_table <- dplyr::bind_rows(lapply(uni_cc_specs, function(spec) {
  fit <- fit_uni(spec$formula, cox_dat)
  tidy_cox(fit, paste0("Univariable, complete cases: ", spec$name)) |>
    dplyr::mutate(n = fit$n, n_events = fit$nevent)
}))
write_table(uni_cc_table, "cox_univariable_complete_case.csv")

# Sensitivity model: replace ECOG with physician Karnofsky score.
sens_dat <- dat |>
  dplyr::filter(!is.na(ph.karno), !is.na(wt.loss), !is.na(age), !is.na(sex_label)) |>
  dplyr::mutate(
    sex_label = stats::relevel(sex_label, ref = "Male"),
    age_10 = age / 10,
    wt_loss_5 = wt.loss / 5,
    karno_md_10 = ph.karno / 10
  )
fit_sens <- survival::coxph(
  Surv(time, event) ~ age_10 + sex_label + karno_md_10 + wt_loss_5,
  data = sens_dat,
  ties = "efron",
  x = TRUE
)
sens_table <- tidy_cox(fit_sens, "Sensitivity: Karnofsky instead of ECOG") |>
  dplyr::mutate(n = fit_sens$n, n_events = fit_sens$nevent)
write_table(sens_table, "cox_sensitivity_karno.csv")

model_fit_summary <- tibble::tibble(
  model = c("Primary multivariable", "Sensitivity: Karnofsky instead of ECOG"),
  n = c(fit_multi$n, fit_sens$n),
  n_events = c(fit_multi$nevent, fit_sens$nevent),
  concordance = c(broom::glance(fit_multi)$concordance, broom::glance(fit_sens)$concordance),
  concordance_se = c(
    unname(summary(fit_multi)$concordance[["se(C)"]]),
    unname(summary(fit_sens)$concordance[["se(C)"]])
  ),
  likelihood_ratio = c(fit_multi$score, fit_sens$score),
  lr_test = c(
    2 * (fit_multi$loglik[2] - fit_multi$loglik[1]),
    2 * (fit_sens$loglik[2] - fit_sens$loglik[1])
  ),
  lr_df = c(length(stats::coef(fit_multi)), length(stats::coef(fit_sens))),
  aic = c(stats::AIC(fit_multi), stats::AIC(fit_sens)),
  logtest_p = c(broom::glance(fit_multi)$p.value.log, broom::glance(fit_sens)$p.value.log)
) |>
  dplyr::mutate(
    lr_p = stats::pchisq(lr_test, df = lr_df, lower.tail = FALSE),
    lr_p_formatted = fmt_p(lr_p)
  )
write_table(model_fit_summary, "cox_model_fit_summary.csv")

# Combined table for the report: complete-case univariable HRs beside adjusted HRs.
report_terms <- multi_table |>
  dplyr::select(term, adj_hr = hr, adj_low = conf_low, adj_high = conf_high, adj_p = p_value,
                adj_hr_ci = hr_ci, adj_p_formatted = p_formatted)

uni_cc_terms <- uni_cc_table |>
  dplyr::select(term, uni_hr = hr, uni_low = conf_low, uni_high = conf_high, uni_p = p_value,
                uni_hr_ci = hr_ci, uni_p_formatted = p_formatted)

cox_report_table <- dplyr::left_join(report_terms, uni_cc_terms, by = "term") |>
  dplyr::mutate(
    label = dplyr::recode(
      term,
      age_10 = "Age (per 10 years)",
      sex_labelFemale = "Female vs male",
      `ecog_groupECOG 1` = "ECOG 1 vs ECOG 0",
      `ecog_groupECOG 2+` = "ECOG 2+ vs ECOG 0",
      wt_loss_5 = "Weight loss (per 5 lb)"
    )
  )
write_table(cox_report_table, "cox_report_table.csv")

# ---------------------------------------------------------------------------
# Forest plot of the primary multivariable model
# ---------------------------------------------------------------------------
forest_df <- multi_table |>
  dplyr::mutate(
    label = dplyr::recode(
      term,
      age_10 = "Age (per 10 years)",
      sex_labelFemale = "Female vs male",
      `ecog_groupECOG 1` = "ECOG 1 vs ECOG 0",
      `ecog_groupECOG 2+` = "ECOG 2+ vs ECOG 0",
      wt_loss_5 = "Weight loss (per 5 lb)"
    ),
    label = factor(label, levels = rev(label))
  )

p_forest <- ggplot2::ggplot(forest_df, ggplot2::aes(x = hr, y = label)) +
  ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = conf_low, xmax = conf_high),
    orientation = "y", width = 0.18, colour = "#0072B2"
  ) +
  ggplot2::geom_point(size = 2.8, colour = "#0072B2") +
  ggplot2::scale_x_log10() +
  ggplot2::labs(
    title = "Adjusted hazard ratios from the primary Cox model",
    subtitle = sprintf("Complete cases: n = %d, deaths = %d", fit_multi$n, fit_multi$nevent),
    x = "Hazard ratio (log scale)",
    y = NULL,
    caption = "Reference groups: male sex and ECOG 0. Horizontal bars are 95% confidence intervals."
  ) +
  theme_project()
save_plot(p_forest, "cox_forest_multivariable.png", width = 8.2, height = 5.2)

# Forest plot of univariable associations on available cases.
uni_forest <- uni_table |>
  dplyr::mutate(
    label = paste0(model, ": ", term),
    label = dplyr::recode(
      label,
      "Age (per 10 years): age_10" = "Age (per 10 years)",
      "Sex: sex_labelFemale" = "Female vs male",
      "Age group: age_group60-69 years" = "Age 60-69 vs <60",
      "Age group: age_group>=70 years" = "Age >=70 vs <60",
      "ECOG group: ecog_groupECOG 1" = "ECOG 1 vs ECOG 0",
      "ECOG group: ecog_groupECOG 2+" = "ECOG 2+ vs ECOG 0",
      "Physician Karnofsky (per 10 points): karno_md_10" = "Physician Karnofsky (per 10 points)",
      "Patient Karnofsky (per 10 points): karno_pt_10" = "Patient Karnofsky (per 10 points)",
      "Weight loss (per 5 lb): wt_loss_5" = "Weight loss (per 5 lb)",
      "Meal calories (per 100 kcal): meal_100" = "Meal calories (per 100 kcal)"
    ),
    label = factor(label, levels = rev(unique(label)))
  )

p_uni <- ggplot2::ggplot(uni_forest, ggplot2::aes(x = hr, y = label)) +
  ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = conf_low, xmax = conf_high),
    orientation = "y", width = 0.18, colour = "#D55E00"
  ) +
  ggplot2::geom_point(size = 2.6, colour = "#D55E00") +
  ggplot2::scale_x_log10() +
  ggplot2::labs(
    title = "Univariable Cox hazard ratios",
    subtitle = "Each model uses patients with the outcome and that covariate observed",
    x = "Hazard ratio (log scale)",
    y = NULL
  ) +
  theme_project()
save_plot(p_uni, "cox_forest_univariable.png", width = 8.6, height = 6.2)

saveRDS(
  list(
    univariable = uni_fits,
    primary = fit_multi,
    sensitivity = fit_sens,
    primary_data = cox_dat,
    sensitivity_data = sens_dat,
    multi_table = multi_table,
    uni_table = uni_table,
    report_table = cox_report_table,
    fit_summary = model_fit_summary
  ),
  file.path(paths$models, "cox_models.rds")
)

message("Primary multivariable Cox model:")
print(summary(fit_multi))
message("04_cox_regression.R complete.")
