# 03_kaplan_meier.R
# Kaplan-Meier estimation of survival, overall and by patient group,
# with median survival, confidence intervals, risk tables, and log-rank tests.
#
# Run from the repository root after 01_data_preparation.R:
#   Rscript 03_kaplan_meier.R

source("R/helpers.R")
require_packages(c("survival", "survminer", "dplyr", "tidyr", "ggplot2", "readr", "broom"))
ensure_output_dirs()

analysis_path <- file.path(paths$data, "lung_analysis.rds")
if (!file.exists(analysis_path)) {
  stop("Run 01_data_preparation.R before 03_kaplan_meier.R.", call. = FALSE)
}

dat <- readRDS(analysis_path)

# Survival object. event = 1 when status == 2 (dead); status == 1 is censored.
surv_obj <- survival::Surv(time = dat$time, event = dat$event)

# ---------------------------------------------------------------------------
# Helper: median survival and survival probabilities at fixed horizons
# ---------------------------------------------------------------------------
km_summary_table <- function(fit, data, group_var = NULL) {
  tab <- summary(fit)$table
  if (is.null(group_var)) {
    out <- tibble::tibble(
      group = "Overall",
      n = unname(tab["records"]),
      events = unname(tab["events"]),
      median_days = unname(tab["median"]),
      median_lcl = unname(tab["0.95LCL"]),
      median_ucl = unname(tab["0.95UCL"])
    )
  } else {
    tab <- as.data.frame(tab)
    out <- tibble::tibble(
      group = sub(paste0("^", group_var, "="), "", rownames(tab)),
      n = tab$records,
      events = tab$events,
      median_days = tab$median,
      median_lcl = tab$`0.95LCL`,
      median_ucl = tab$`0.95UCL`
    )
  }

  horizons <- c(180, 365, 730)
  surv_probs <- summary(fit, times = horizons, extend = TRUE)

  if (is.null(group_var)) {
    prob_tbl <- tibble::tibble(
      group = "Overall",
      surv_180 = surv_probs$surv[surv_probs$time == 180],
      surv_180_lcl = surv_probs$lower[surv_probs$time == 180],
      surv_180_ucl = surv_probs$upper[surv_probs$time == 180],
      surv_365 = surv_probs$surv[surv_probs$time == 365],
      surv_365_lcl = surv_probs$lower[surv_probs$time == 365],
      surv_365_ucl = surv_probs$upper[surv_probs$time == 365],
      surv_730 = surv_probs$surv[surv_probs$time == 730],
      surv_730_lcl = surv_probs$lower[surv_probs$time == 730],
      surv_730_ucl = surv_probs$upper[surv_probs$time == 730]
    )
  } else {
    # summary() returns one block per stratum, ordered as the fit strata.
    strata_names <- sub(paste0("^", group_var, "="), "", as.character(surv_probs$strata))
    prob_tbl <- tibble::tibble(
      group = strata_names,
      time = surv_probs$time,
      surv = surv_probs$surv,
      lower = surv_probs$lower,
      upper = surv_probs$upper
    ) |>
      tidyr::pivot_wider(
        names_from = time,
        values_from = c(surv, lower, upper),
        names_glue = "{.value}_{time}"
      ) |>
      dplyr::rename(
        surv_180 = surv_180,
        surv_180_lcl = lower_180,
        surv_180_ucl = upper_180,
        surv_365 = surv_365,
        surv_365_lcl = lower_365,
        surv_365_ucl = upper_365,
        surv_730 = surv_730,
        surv_730_lcl = lower_730,
        surv_730_ucl = upper_730
      )
  }

  dplyr::left_join(out, prob_tbl, by = "group") |>
    dplyr::mutate(
      median_ci = ifelse(
        is.na(median_days),
        "Not reached",
        sprintf("%.0f (%.0f-%.0f)", median_days, median_lcl, median_ucl)
      ),
      surv_365_pct = sprintf(
        "%.1f%% (%.1f-%.1f)",
        100 * surv_365, 100 * surv_365_lcl, 100 * surv_365_ucl
      )
    )
}

logrank_row <- function(formula, data, comparison) {
  test <- survival::survdiff(formula, data = data)
  df <- length(test$n) - 1
  p <- stats::pchisq(test$chisq, df = df, lower.tail = FALSE)
  tibble::tibble(
    comparison = comparison,
    chisq = unname(test$chisq),
    df = df,
    p_value = p,
    p_formatted = fmt_p(p)
  )
}

save_km_plot <- function(fit, data, filename, title, legend_title, palette, legend_labs,
                         xlab = "Days since study entry") {
  plt <- survminer::ggsurvplot(
    fit,
    data = data,
    conf.int = TRUE,
    risk.table = TRUE,
    risk.table.height = 0.28,
    risk.table.y.text = FALSE,
    censor = TRUE,
    surv.median.line = "hv",
    xlab = xlab,
    ylab = "Survival probability",
    title = title,
    legend.title = legend_title,
    legend.labs = legend_labs,
    palette = palette,
    ggtheme = theme_project(),
    break.time.by = 180,
    xlim = c(0, max(data$time))
  )
  # ggsurvplot returns a list; arrange curve and risk table for a single PNG.
  combined <- survminer::arrange_ggsurvplots(list(plt), print = FALSE, ncol = 1, nrow = 1)
  ggplot2::ggsave(
    filename = file.path(paths$figures, filename),
    plot = combined,
    width = 8.5,
    height = 7.2,
    dpi = 150,
    bg = "white"
  )
  invisible(plt)
}

# ---------------------------------------------------------------------------
# Overall Kaplan-Meier curve
# ---------------------------------------------------------------------------
fit_overall <- survival::survfit(surv_obj ~ 1, data = dat, conf.type = "log-log")
overall_summary <- km_summary_table(fit_overall, dat)
write_table(overall_summary, "km_overall_summary.csv")

# ggsurvplot for a single curve still benefits from a risk table.
plt_overall <- survminer::ggsurvplot(
  fit_overall,
  data = dat,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.height = 0.25,
  censor = TRUE,
  surv.median.line = "hv",
  xlab = "Days since study entry",
  ylab = "Survival probability",
  title = "Overall Kaplan-Meier survival curve",
  legend.title = "",
  legend.labs = "Overall",
  palette = "#333333",
  ggtheme = theme_project(),
  break.time.by = 180
)
combined_overall <- survminer::arrange_ggsurvplots(list(plt_overall), print = FALSE)
ggplot2::ggsave(
  file.path(paths$figures, "km_overall.png"),
  plot = combined_overall,
  width = 8.5, height = 7.0, dpi = 150, bg = "white"
)

# A cleaner ggplot version of the overall curve for the README and report.
overall_df <- broom::tidy(fit_overall) |>
  dplyr::mutate(
    time = time,
    surv = estimate,
    lower = conf.low,
    upper = conf.high
  )
# broom::tidy.survfit uses different column names depending on version; standardise.
if (!"estimate" %in% names(broom::tidy(fit_overall))) {
  stop("Unexpected broom::tidy.survfit columns.", call. = FALSE)
}

p_overall_clean <- ggplot2::ggplot(overall_df, ggplot2::aes(x = time, y = estimate)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high), fill = "#0072B2", alpha = 0.18) +
  ggplot2::geom_step(colour = "#0072B2", linewidth = 0.9) +
  ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  ggplot2::coord_cartesian(ylim = c(0, 1), xlim = c(0, max(dat$time))) +
  ggplot2::labs(
    title = "Overall survival probability over follow-up",
    subtitle = sprintf(
      "Median survival %s days",
      overall_summary$median_ci[1]
    ),
    x = "Days since study entry",
    y = "Estimated survival probability",
    caption = "Shaded band: 95% confidence interval (log-log). Dashed line: median survival."
  ) +
  theme_project()
save_plot(p_overall_clean, "km_overall_clean.png", width = 8, height = 5.2)

# ---------------------------------------------------------------------------
# Grouped curves and log-rank tests
# ---------------------------------------------------------------------------
fit_sex <- survival::survfit(Surv(time, event) ~ sex_label, data = dat, conf.type = "log-log")
sex_summary <- km_summary_table(fit_sex, dat, group_var = "sex_label")
write_table(sex_summary, "km_by_sex.csv")

save_km_plot(
  fit_sex, dat, "km_by_sex.png",
  title = "Survival by sex",
  legend_title = "Sex",
  palette = unname(palette_groups[c("Male", "Female")]),
  legend_labs = c("Male", "Female")
)

dat_ecog <- dat |> dplyr::filter(!is.na(ecog_group))
fit_ecog <- survival::survfit(Surv(time, event) ~ ecog_group, data = dat_ecog, conf.type = "log-log")
ecog_summary <- km_summary_table(fit_ecog, dat_ecog, group_var = "ecog_group")
write_table(ecog_summary, "km_by_ecog.csv")

save_km_plot(
  fit_ecog, dat_ecog, "km_by_ecog.png",
  title = "Survival by physician ECOG performance status",
  legend_title = "ECOG",
  palette = unname(palette_groups[c("ECOG 0", "ECOG 1", "ECOG 2+")]),
  legend_labs = c("ECOG 0", "ECOG 1", "ECOG 2+")
)

fit_age <- survival::survfit(Surv(time, event) ~ age_group, data = dat, conf.type = "log-log")
age_summary <- km_summary_table(fit_age, dat, group_var = "age_group")
write_table(age_summary, "km_by_age_group.csv")

save_km_plot(
  fit_age, dat, "km_by_age_group.png",
  title = "Survival by age group",
  legend_title = "Age group",
  palette = unname(palette_groups[c("<60 years", "60-69 years", ">=70 years")]),
  legend_labs = c("<60 years", "60-69 years", ">=70 years")
)

# Clean grouped curves without risk tables, for the README.
plot_grouped_clean <- function(fit, title, legend_title, colours) {
  td <- broom::tidy(fit)
  # strata labels look like "sex_label=Male"
  td <- td |>
    dplyr::mutate(group = sub("^[^=]+=", "", strata))
  ggplot2::ggplot(td, ggplot2::aes(x = time, y = estimate, colour = group, fill = group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high), alpha = 0.12, colour = NA) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = title,
      x = "Days since study entry",
      y = "Estimated survival probability",
      colour = legend_title,
      fill = legend_title,
      caption = "Shaded bands: 95% confidence intervals. Teaching dataset; not Kenyan population data."
    ) +
    theme_project()
}

save_plot(
  plot_grouped_clean(
    fit_sex, "Survival differs by sex", "Sex",
    c("Male" = unname(palette_groups["Male"]), "Female" = unname(palette_groups["Female"]))
  ),
  "km_by_sex_clean.png"
)
save_plot(
  plot_grouped_clean(
    fit_ecog, "Survival differs by ECOG performance status", "ECOG",
    c("ECOG 0" = unname(palette_groups["ECOG 0"]),
      "ECOG 1" = unname(palette_groups["ECOG 1"]),
      "ECOG 2+" = unname(palette_groups["ECOG 2+"]))
  ),
  "km_by_ecog_clean.png"
)
save_plot(
  plot_grouped_clean(
    fit_age, "Survival by age group", "Age group",
    c("<60 years" = unname(palette_groups["<60 years"]),
      "60-69 years" = unname(palette_groups["60-69 years"]),
      ">=70 years" = unname(palette_groups[">=70 years"]))
  ),
  "km_by_age_clean.png"
)

logrank_results <- dplyr::bind_rows(
  logrank_row(Surv(time, event) ~ sex_label, dat, "Sex (male vs female)"),
  logrank_row(Surv(time, event) ~ ecog_group, dat_ecog, "ECOG group (0 vs 1 vs 2+)"),
  logrank_row(Surv(time, event) ~ age_group, dat, "Age group (<60, 60-69, >=70)")
)
write_table(logrank_results, "logrank_tests.csv")

# Pairwise log-rank tests for ECOG and age, with a note that these are descriptive.
pairwise_ecog <- survminer::pairwise_survdiff(
  Surv(time, event) ~ ecog_group,
  data = dat_ecog,
  p.adjust.method = "BH"
)
pairwise_age <- survminer::pairwise_survdiff(
  Surv(time, event) ~ age_group,
  data = dat,
  p.adjust.method = "BH"
)

pairwise_to_table <- function(pw, comparison) {
  pmat <- pw$p.value
  idx <- which(!is.na(pmat), arr.ind = TRUE)
  tibble::tibble(
    comparison = comparison,
    group_a = rownames(pmat)[idx[, 1]],
    group_b = colnames(pmat)[idx[, 2]],
    p_value_bh = pmat[idx],
    p_formatted = fmt_p(pmat[idx])
  )
}

pairwise_tbl <- dplyr::bind_rows(
  pairwise_to_table(pairwise_ecog, "ECOG"),
  pairwise_to_table(pairwise_age, "Age group")
)
write_table(pairwise_tbl, "logrank_pairwise_bh.csv")

saveRDS(
  list(
    overall = fit_overall,
    sex = fit_sex,
    ecog = fit_ecog,
    age = fit_age,
    overall_summary = overall_summary,
    sex_summary = sex_summary,
    ecog_summary = ecog_summary,
    age_summary = age_summary,
    logrank = logrank_results
  ),
  file.path(paths$models, "kaplan_meier_fits.rds")
)

message("Overall median survival: ", overall_summary$median_ci[1], " days")
message("Log-rank tests:")
print(logrank_results)
message("03_kaplan_meier.R complete.")
