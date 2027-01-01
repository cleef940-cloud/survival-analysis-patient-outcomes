# 02_exploratory_analysis.R
# Descriptive summaries of follow-up, vital status, and patient characteristics.
#
# Run from the repository root after 01_data_preparation.R:
#   Rscript 02_exploratory_analysis.R

source("R/helpers.R")
require_packages(c("dplyr", "tidyr", "ggplot2", "readr", "survival", "scales", "patchwork"))
ensure_output_dirs()

analysis_path <- file.path(paths$data, "lung_analysis.rds")
if (!file.exists(analysis_path)) {
  stop("Run 01_data_preparation.R before 02_exploratory_analysis.R.", call. = FALSE)
}

dat <- readRDS(analysis_path)

# ---------------------------------------------------------------------------
# Cohort overview
# ---------------------------------------------------------------------------
overview <- tibble::tibble(
  characteristic = c(
    "Patients",
    "Deaths",
    "Censored",
    "Median follow-up (days)",
    "Minimum follow-up (days)",
    "Maximum follow-up (days)",
    "Median age (years)",
    "Male",
    "Female"
  ),
  value = c(
    nrow(dat),
    sum(dat$event == 1),
    sum(dat$event == 0),
    stats::median(dat$time),
    min(dat$time),
    max(dat$time),
    stats::median(dat$age),
    sum(dat$sex == 1),
    sum(dat$sex == 2)
  )
)
write_table(overview, "cohort_overview.csv")

# ---------------------------------------------------------------------------
# Table 1: baseline characteristics, overall and by sex
# ---------------------------------------------------------------------------
continuous_summary <- function(x) {
  x <- x[!is.na(x)]
  sprintf(
    "%.1f (%.1f); median %.1f [%.1f, %.1f]; n=%d",
    mean(x), stats::sd(x), stats::median(x),
    stats::quantile(x, 0.25), stats::quantile(x, 0.75), length(x)
  )
}

table1_block <- function(df, group_name) {
  tibble::tibble(
    group = group_name,
    n = nrow(df),
    deaths = sum(df$event == 1),
    age = continuous_summary(df$age),
    ph_karno = continuous_summary(df$ph.karno),
    pat_karno = continuous_summary(df$pat.karno),
    meal_cal = continuous_summary(df$meal.cal),
    wt_loss = continuous_summary(df$wt.loss),
    ecog_0 = sum(df$ph.ecog == 0, na.rm = TRUE),
    ecog_1 = sum(df$ph.ecog == 1, na.rm = TRUE),
    ecog_2 = sum(df$ph.ecog == 2, na.rm = TRUE),
    ecog_3 = sum(df$ph.ecog == 3, na.rm = TRUE),
    ecog_missing = sum(is.na(df$ph.ecog)),
    followup_median = stats::median(df$time)
  )
}

table1 <- dplyr::bind_rows(
  table1_block(dat, "Overall"),
  table1_block(dplyr::filter(dat, sex_label == "Male"), "Male"),
  table1_block(dplyr::filter(dat, sex_label == "Female"), "Female")
)
write_table(table1, "table1_baseline_by_sex.csv")

# A longer, report-friendly Table 1 with one row per characteristic.
fmt_cont <- function(x) {
  observed <- x[!is.na(x)]
  sprintf(
    "%.1f (%.1f)",
    mean(observed), stats::sd(observed)
  )
}
fmt_n_pct <- function(n, denom) {
  sprintf("%d (%.1f%%)", n, 100 * n / denom)
}

make_table1_long <- function(df) {
  n <- nrow(df)
  tibble::tibble(
    characteristic = c(
      "N",
      "Deaths, n (%)",
      "Age, mean (SD), years",
      "Age <60 years, n (%)",
      "Age 60-69 years, n (%)",
      "Age >=70 years, n (%)",
      "Male, n (%)",
      "Female, n (%)",
      "ECOG 0, n (%)",
      "ECOG 1, n (%)",
      "ECOG 2, n (%)",
      "ECOG 3, n (%)",
      "ECOG missing, n",
      "Physician Karnofsky, mean (SD)",
      "Patient Karnofsky, mean (SD)",
      "Meal calories, mean (SD)",
      "Weight loss, mean (SD), lb",
      "Weight loss missing, n",
      "Meal calories missing, n",
      "Median follow-up, days"
    ),
    value = c(
      as.character(n),
      fmt_n_pct(sum(df$event == 1), n),
      fmt_cont(df$age),
      fmt_n_pct(sum(df$age_group == "<60 years"), n),
      fmt_n_pct(sum(df$age_group == "60-69 years"), n),
      fmt_n_pct(sum(df$age_group == ">=70 years"), n),
      fmt_n_pct(sum(df$sex_label == "Male"), n),
      fmt_n_pct(sum(df$sex_label == "Female"), n),
      fmt_n_pct(sum(df$ph.ecog == 0, na.rm = TRUE), n),
      fmt_n_pct(sum(df$ph.ecog == 1, na.rm = TRUE), n),
      fmt_n_pct(sum(df$ph.ecog == 2, na.rm = TRUE), n),
      fmt_n_pct(sum(df$ph.ecog == 3, na.rm = TRUE), n),
      as.character(sum(is.na(df$ph.ecog))),
      fmt_cont(df$ph.karno),
      fmt_cont(df$pat.karno),
      fmt_cont(df$meal.cal),
      fmt_cont(df$wt.loss),
      as.character(sum(is.na(df$wt.loss))),
      as.character(sum(is.na(df$meal.cal))),
      as.character(stats::median(df$time))
    )
  )
}

table1_overall <- make_table1_long(dat) |>
  dplyr::rename(overall = value)
table1_male <- make_table1_long(dplyr::filter(dat, sex_label == "Male")) |>
  dplyr::rename(male = value)
table1_female <- make_table1_long(dplyr::filter(dat, sex_label == "Female")) |>
  dplyr::rename(female = value)

table1_report <- table1_overall |>
  dplyr::left_join(table1_male, by = "characteristic") |>
  dplyr::left_join(table1_female, by = "characteristic")
write_table(table1_report, "table1_report.csv")

# Characteristics by ECOG group, used to interpret later survival differences.
ecog_summary <- dat |>
  dplyr::filter(!is.na(ecog_group)) |>
  dplyr::group_by(ecog_group) |>
  dplyr::summarise(
    n = dplyr::n(),
    deaths = sum(event == 1),
    pct_dead = round(100 * mean(event == 1), 1),
    median_age = stats::median(age),
    pct_female = round(100 * mean(sex_label == "Female"), 1),
    median_wt_loss = stats::median(wt.loss, na.rm = TRUE),
    .groups = "drop"
  )
write_table(ecog_summary, "characteristics_by_ecog.csv")

# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
p_time <- ggplot2::ggplot(dat, ggplot2::aes(x = time, fill = status_label)) +
  ggplot2::geom_histogram(bins = 30, colour = "white", alpha = 0.9) +
  ggplot2::scale_fill_manual(values = c("Censored" = "#56B4E9", "Dead" = "#D55E00")) +
  ggplot2::labs(
    title = "Distribution of observed follow-up time",
    subtitle = "NCCTG lung cancer teaching dataset",
    x = "Follow-up time (days)",
    y = "Number of patients",
    fill = "Vital status",
    caption = "Status coding in the source data: 1 = censored, 2 = dead."
  ) +
  theme_project()

p_age <- ggplot2::ggplot(dat, ggplot2::aes(x = age, fill = sex_label)) +
  ggplot2::geom_histogram(bins = 16, colour = "white", alpha = 0.9, position = "dodge") +
  ggplot2::scale_fill_manual(values = palette_groups) +
  ggplot2::labs(
    title = "Age distribution by sex",
    x = "Age (years)",
    y = "Number of patients",
    fill = "Sex"
  ) +
  theme_project()

p_ecog <- dat |>
  dplyr::filter(!is.na(ecog_label)) |>
  ggplot2::ggplot(ggplot2::aes(x = ecog_label, fill = sex_label)) +
  ggplot2::geom_bar(position = "dodge") +
  ggplot2::scale_fill_manual(values = palette_groups) +
  ggplot2::labs(
    title = "Physician ECOG performance score",
    subtitle = "One patient has missing ECOG and is omitted from this figure",
    x = NULL,
    y = "Number of patients",
    fill = "Sex"
  ) +
  theme_project() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))

missing_plot_data <- readr::read_csv(
  file.path(paths$tables, "missing_data_audit.csv"),
  show_col_types = FALSE
) |>
  dplyr::filter(variable %in% c(
    "inst", "time", "status", "age", "sex", "ph.ecog",
    "ph.karno", "pat.karno", "meal.cal", "wt.loss"
  )) |>
  dplyr::mutate(variable = factor(variable, levels = rev(variable)))

p_miss <- ggplot2::ggplot(missing_plot_data, ggplot2::aes(x = pct_missing, y = variable)) +
  ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = paste0(n_missing, " (", pct_missing, "%)")),
    hjust = -0.1, size = 3.3
  ) +
  ggplot2::scale_x_continuous(limits = c(0, 30), expand = ggplot2::expansion(mult = c(0, 0.02))) +
  ggplot2::labs(
    title = "Missing data in the lung teaching dataset",
    x = "Percent missing",
    y = NULL,
    caption = "Meal calories have the most missing values and are omitted from the primary Cox model."
  ) +
  theme_project()

save_plot(p_time, "eda_followup_time.png", width = 8, height = 5)
save_plot(p_age, "eda_age_by_sex.png", width = 8, height = 5)
save_plot(p_ecog, "eda_ecog_by_sex.png", width = 8.5, height = 5.2)
save_plot(p_miss, "eda_missingness.png", width = 8, height = 5)

combined <- (p_time | p_miss) / (p_age | p_ecog) +
  patchwork::plot_annotation(
    title = "Exploratory summaries of the NCCTG lung cancer cohort",
    caption = "Teaching dataset from the survival package. Not Kenyan population data."
  )
save_plot(combined, "eda_overview_panel.png", width = 12, height = 9)

# Correlation among performance measures, on pairwise complete observations.
perf <- dat |>
  dplyr::select(ph.ecog, ph.karno, pat.karno, meal.cal, wt.loss, age)
cor_mat <- stats::cor(perf, use = "pairwise.complete.obs")
cor_tbl <- as.data.frame(round(cor_mat, 3))
cor_tbl$variable <- rownames(cor_tbl)
cor_tbl <- cor_tbl[, c("variable", setdiff(names(cor_tbl), "variable"))]
write_table(cor_tbl, "correlation_performance_measures.csv")

message("Exploratory tables and figures written to outputs/.")
message("02_exploratory_analysis.R complete.")
print(overview)
print(table1_report)
