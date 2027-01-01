# 05_model_diagnostics.R
# Check the primary Cox model: proportional hazards, functional form,
# influential observations, and discrimination. If a proportional-hazards
# violation is found, fit a stratified or time-varying alternative and
# compare it with the primary model.
#
# Run from the repository root after 04_cox_regression.R:
#   Rscript 05_model_diagnostics.R

source("R/helpers.R")
require_packages(c("survival", "survminer", "dplyr", "tidyr", "ggplot2", "broom", "readr"))
ensure_output_dirs()

model_path <- file.path(paths$models, "cox_models.rds")
if (!file.exists(model_path)) {
  stop("Run 04_cox_regression.R before 05_model_diagnostics.R.", call. = FALSE)
}

models <- readRDS(model_path)
fit <- models$primary
dat <- models$primary_data

# ---------------------------------------------------------------------------
# Proportional hazards: Schoenfeld residuals and cox.zph
# ---------------------------------------------------------------------------
zph <- survival::cox.zph(fit, transform = "km")

zph_table <- tibble::tibble(
  term = rownames(zph$table),
  chisq = zph$table[, "chisq"],
  df = zph$table[, "df"],
  p_value = zph$table[, "p"],
  p_formatted = fmt_p(zph$table[, "p"])
)
write_table(zph_table, "cox_zph_schoenfeld.csv")

# Save Schoenfeld residual plots.
png(
  filename = file.path(paths$figures, "cox_schoenfeld_residuals.png"),
  width = 9, height = 8, units = "in", res = 150
)
op <- par(mfrow = c(3, 2), mar = c(4, 4, 2.5, 1))
plot(zph)
par(op)
dev.off()

ph_violations <- zph_table |>
  dplyr::filter(term != "GLOBAL", p_value < 0.05)
global_ph_p <- zph_table$p_value[zph_table$term == "GLOBAL"]
ph_ok <- nrow(ph_violations) == 0 && global_ph_p >= 0.05

message("Proportional hazards test (cox.zph, KM transform):")
print(zph_table)

# ---------------------------------------------------------------------------
# Functional form: martingale residuals from models that omit each
# continuous covariate, plotted against that covariate.
# A smooth near a straight line supports a linear term.
# ---------------------------------------------------------------------------
martingale_plot <- function(omit_formula, data, x, xlab, filename) {
  fit_omit <- survival::coxph(omit_formula, data = data, ties = "efron")
  resid_m <- stats::residuals(fit_omit, type = "martingale")
  plot_df <- tibble::tibble(x = data[[x]], martingale = resid_m)
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = x, y = martingale)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_point(alpha = 0.55, colour = "#0072B2") +
    ggplot2::geom_smooth(method = "loess", se = TRUE, colour = "#D55E00", linewidth = 0.8) +
    ggplot2::labs(
      title = paste("Martingale residuals and", xlab),
      subtitle = "Residuals from a Cox model that omits this covariate",
      x = xlab,
      y = "Martingale residual",
      caption = "A roughly linear smooth supports entering the covariate as a linear term."
    ) +
    theme_project()
  save_plot(p, filename, width = 7.5, height = 5)
  invisible(p)
}

martingale_plot(
  Surv(time, event) ~ sex_label + ecog_group + wt_loss_5,
  dat, "age", "Age (years)", "cox_martingale_age.png"
)
martingale_plot(
  Surv(time, event) ~ age_10 + sex_label + ecog_group,
  dat, "wt.loss", "Weight loss (lb)", "cox_martingale_wt_loss.png"
)

# Deviance residuals from the primary model, for outlier screening.
dev_df <- tibble::tibble(
  patient_id = dat$patient_id,
  time = dat$time,
  event = dat$event,
  deviance = stats::residuals(fit, type = "deviance"),
  martingale = stats::residuals(fit, type = "martingale")
)
write_table(dev_df, "cox_deviance_residuals.csv")

p_dev <- ggplot2::ggplot(dev_df, ggplot2::aes(x = time, y = deviance, colour = factor(event))) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
  ggplot2::geom_hline(yintercept = c(-3, 3), linetype = "dashed", colour = "grey60") +
  ggplot2::geom_point(alpha = 0.7) +
  ggplot2::scale_colour_manual(
    values = c("0" = "#56B4E9", "1" = "#D55E00"),
    labels = c("0" = "Censored", "1" = "Dead")
  ) +
  ggplot2::labs(
    title = "Deviance residuals from the primary Cox model",
    x = "Follow-up time (days)",
    y = "Deviance residual",
    colour = "Vital status",
    caption = "Dashed lines mark residuals of -3 and 3."
  ) +
  theme_project()
save_plot(p_dev, "cox_deviance_residuals.png", width = 8, height = 5)

# ---------------------------------------------------------------------------
# Influential observations: dfbeta
# dfbeta approximates the change in each coefficient if one patient is removed.
# ---------------------------------------------------------------------------
dfb <- stats::residuals(fit, type = "dfbeta")
colnames(dfb) <- names(stats::coef(fit))
dfb_df <- as.data.frame(dfb)
dfb_df$patient_id <- dat$patient_id
dfb_df$time <- dat$time
dfb_df$event <- dat$event

# Flag patients whose absolute dfbeta exceeds 2/sqrt(n) for any coefficient.
# This is a screening rule, not a reason to delete observations automatically.
threshold <- 2 / sqrt(fit$n)
dfb_long <- dfb_df |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(names(stats::coef(fit))),
    names_to = "term",
    values_to = "dfbeta"
  ) |>
  dplyr::mutate(flag = abs(dfbeta) > threshold)

influence_flags <- dfb_long |>
  dplyr::group_by(patient_id, time, event) |>
  dplyr::summarise(
    max_abs_dfbeta = max(abs(dfbeta)),
    flagged = any(flag),
    .groups = "drop"
  ) |>
  dplyr::arrange(dplyr::desc(max_abs_dfbeta))
write_table(influence_flags, "cox_influence_dfbeta.csv")
write_table(
  tibble::tibble(
    n = fit$n,
    threshold_2_over_sqrt_n = threshold,
    n_flagged = sum(influence_flags$flagged)
  ),
  "cox_influence_summary.csv"
)

p_dfb <- ggplot2::ggplot(dfb_long, ggplot2::aes(x = patient_id, y = dfbeta)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
  ggplot2::geom_hline(yintercept = c(-threshold, threshold), linetype = "dashed", colour = "grey40") +
  ggplot2::geom_point(ggplot2::aes(colour = flag), size = 1.4, alpha = 0.8) +
  ggplot2::scale_colour_manual(values = c("FALSE" = "#0072B2", "TRUE" = "#D55E00"), guide = "none") +
  ggplot2::facet_wrap(~ term, scales = "free_y", ncol = 2) +
  ggplot2::labs(
    title = "Dfbeta influence diagnostics for the primary Cox model",
    subtitle = sprintf("Dashed lines: +/- 2/sqrt(n) = %.3f", threshold),
    x = "Patient identifier",
    y = "Dfbeta",
    caption = "Flagged points are screened for influence. The primary model retains all complete cases."
  ) +
  theme_project()
save_plot(p_dfb, "cox_dfbeta.png", width = 9, height = 7)

# ---------------------------------------------------------------------------
# Discrimination
# ---------------------------------------------------------------------------
conc <- summary(fit)$concordance
discrimination <- tibble::tibble(
  model = "Primary multivariable Cox model",
  n = fit$n,
  n_events = fit$nevent,
  concordance = unname(conc[["C"]]),
  concordance_se = unname(conc[["se(C)"]]),
  concordance_ci_low = concordance - 1.96 * concordance_se,
  concordance_ci_high = concordance + 1.96 * concordance_se
)
write_table(discrimination, "cox_concordance.csv")

# ---------------------------------------------------------------------------
# Address proportional-hazards violations if present
# ---------------------------------------------------------------------------
# Decision rule, applied after seeing cox.zph:
# - If no term and the global test have p < 0.05, retain the primary model.
# - If a categorical covariate violates PH, fit a model stratified by that
#   covariate and compare hazard ratios for the remaining terms.
# - If a continuous covariate violates PH, add a time interaction of the form
#   covariate * log(time) using coxph tt(), and report the time-varying effect.
# Both alternatives are always estimated and saved so the comparison is
# transparent; the written conclusion follows the decision rule above.

# Stratify by ECOG, the strongest categorical prognostic factor.
fit_strata_ecog <- survival::coxph(
  Surv(time, event) ~ age_10 + sex_label + wt_loss_5 + strata(ecog_group),
  data = dat,
  ties = "efron",
  x = TRUE
)

# Stratify by sex, in case the sex curves are non-proportional.
fit_strata_sex <- survival::coxph(
  Surv(time, event) ~ age_10 + ecog_group + wt_loss_5 + strata(sex_label),
  data = dat,
  ties = "efron",
  x = TRUE
)

# Time-varying coefficient for age and for weight loss: beta(t) = beta + theta * log(t).
fit_tt <- survival::coxph(
  Surv(time, event) ~ age_10 + sex_label + ecog_group + wt_loss_5 +
    tt(age_10) + tt(wt_loss_5),
  data = dat,
  ties = "efron",
  tt = function(x, t, ...) x * log(t)
)

# Time-varying coefficient for sex.
fit_tt_sex <- survival::coxph(
  Surv(time, event) ~ age_10 + sex_label + ecog_group + wt_loss_5 + tt(sex_label),
  data = dat,
  ties = "efron",
  tt = function(x, t, ...) as.numeric(x == "Female") * log(t)
)

alt_table <- dplyr::bind_rows(
  broom::tidy(fit_strata_ecog, exponentiate = TRUE, conf.int = TRUE) |>
    dplyr::mutate(model = "Stratified by ECOG"),
  broom::tidy(fit_strata_sex, exponentiate = TRUE, conf.int = TRUE) |>
    dplyr::mutate(model = "Stratified by sex"),
  broom::tidy(fit_tt, exponentiate = FALSE, conf.int = TRUE) |>
    dplyr::mutate(model = "Time interaction: age and weight loss"),
  broom::tidy(fit_tt_sex, exponentiate = FALSE, conf.int = TRUE) |>
    dplyr::mutate(model = "Time interaction: sex")
) |>
  dplyr::transmute(
    model, term,
    estimate, conf_low = conf.low, conf_high = conf.high, p_value = p.value,
    p_formatted = fmt_p(p.value)
  )
write_table(alt_table, "cox_ph_alternatives.csv")

# Re-test PH on the stratified models for the remaining covariates.
zph_strata_ecog <- survival::cox.zph(fit_strata_ecog, transform = "km")
zph_strata_sex <- survival::cox.zph(fit_strata_sex, transform = "km")

zph_alt <- dplyr::bind_rows(
  tibble::tibble(
    model = "Stratified by ECOG",
    term = rownames(zph_strata_ecog$table),
    chisq = zph_strata_ecog$table[, "chisq"],
    df = zph_strata_ecog$table[, "df"],
    p_value = zph_strata_ecog$table[, "p"]
  ),
  tibble::tibble(
    model = "Stratified by sex",
    term = rownames(zph_strata_sex$table),
    chisq = zph_strata_sex$table[, "chisq"],
    df = zph_strata_sex$table[, "df"],
    p_value = zph_strata_sex$table[, "p"]
  )
) |>
  dplyr::mutate(p_formatted = fmt_p(p_value))
write_table(zph_alt, "cox_zph_stratified.csv")

# Choose the reported remedy from the observed PH results.
violating_terms <- ph_violations$term
remedy <- if (ph_ok) {
  "No proportional-hazards violation was detected at the 5% level. The primary Cox model is retained."
} else if (any(grepl("ecog", violating_terms)) && !any(grepl("age_10|wt_loss", violating_terms))) {
  "ECOG showed evidence of non-proportional hazards. A Cox model stratified by ECOG is reported as the remedy; hazard ratios for age, sex, and weight loss are interpreted from that model."
} else if (any(grepl("sex", violating_terms)) && length(violating_terms) == 1) {
  "Sex showed evidence of non-proportional hazards. A Cox model stratified by sex is reported as the remedy."
} else if (any(grepl("age_10|wt_loss", violating_terms))) {
  "A continuous covariate showed evidence of non-proportional hazards. A model with a log-time interaction is reported so the hazard ratio is allowed to change over follow-up."
} else {
  "At least one proportional-hazards test was significant. Stratified and time-interaction models are reported alongside the primary model."
}

decision <- tibble::tibble(
  global_ph_p = global_ph_p,
  n_terms_p_lt_0_05 = nrow(ph_violations),
  violating_terms = paste(violating_terms, collapse = "; "),
  ph_assumption_supported = ph_ok,
  remedy = remedy,
  concordance = discrimination$concordance,
  n_influence_flagged = sum(influence_flags$flagged),
  max_abs_dfbeta = max(influence_flags$max_abs_dfbeta),
  sex_ph_p = zph_table$p_value[zph_table$term == "sex_label"]
)
write_table(decision, "diagnostics_decision.csv")

saveRDS(
  list(
    zph = zph,
    zph_table = zph_table,
    discrimination = discrimination,
    influence_flags = influence_flags,
    fit_strata_ecog = fit_strata_ecog,
    fit_strata_sex = fit_strata_sex,
    fit_tt = fit_tt,
    fit_tt_sex = fit_tt_sex,
    decision = decision
  ),
  file.path(paths$models, "cox_diagnostics.rds")
)

message(remedy)
message("Concordance: ", sprintf("%.3f", discrimination$concordance))
message("05_model_diagnostics.R complete.")
