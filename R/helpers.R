# Shared helpers for the survival-analysis project.
# Scripts are intended to be run from the repository root.

project_root <- function() {
  # Walk upward from the working directory until the first analysis script is found.
  path <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  for (i in seq_len(6)) {
    if (file.exists(file.path(path, "01_data_preparation.R"))) {
      return(path)
    }
    parent <- dirname(path)
    if (identical(parent, path)) break
    path <- parent
  }
  stop("Could not locate the project root. Run scripts from the repository root.", call. = FALSE)
}

ROOT <- project_root()

paths <- list(
  data = file.path(ROOT, "data"),
  figures = file.path(ROOT, "outputs", "figures"),
  tables = file.path(ROOT, "outputs", "tables"),
  models = file.path(ROOT, "outputs", "models"),
  logs = file.path(ROOT, "outputs", "logs")
)

ensure_output_dirs <- function() {
  invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
}

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing R packages: ", paste(missing, collapse = ", "),
      ". Install them with source('packages.R').",
      call. = FALSE
    )
  }
  invisible(lapply(pkgs, library, character.only = TRUE))
}

# Colour-blind friendly palette used across figures.
palette_groups <- c(
  "Male" = "#0072B2",
  "Female" = "#D55E00",
  "<60 years" = "#009E73",
  "60-69 years" = "#0072B2",
  ">=70 years" = "#D55E00",
  "ECOG 0" = "#009E73",
  "ECOG 1" = "#0072B2",
  "ECOG 2+" = "#D55E00",
  "Overall" = "#333333"
)

theme_project <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(colour = "grey30"),
      plot.caption = ggplot2::element_text(colour = "grey40", hjust = 0),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom",
      strip.text = ggplot2::element_text(face = "bold")
    )
}

save_plot <- function(plot, filename, width = 8, height = 5.5, dpi = 150) {
  ggplot2::ggsave(
    filename = file.path(paths$figures, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

write_table <- function(x, filename) {
  utils::write.csv(x, file.path(paths$tables, filename), row.names = FALSE, na = "")
}

fmt_p <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

fmt_hr <- function(hr, low, high) {
  sprintf("%.2f (%.2f-%.2f)", hr, low, high)
}

# Event indicator used by survival::Surv().
# In survival::lung, status is coded 1 = censored and 2 = dead.
event_from_status <- function(status) {
  as.integer(status == 2)
}
