# Install R packages required to reproduce the analysis and render the report.
# Run from the repository root: Rscript packages.R

required <- c(
  "survival",
  "survminer",
  "tidyverse",
  "broom",
  "knitr",
  "rmarkdown",
  "kableExtra",
  "scales",
  "patchwork"
)

repos <- "https://cloud.r-project.org"
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) == 0) {
  message("All required R packages are already installed.")
} else {
  message("Installing: ", paste(missing, collapse = ", "))
  # Install only packages that are absent. Avoid upgrading an existing
  # analysis stack, which can break compiled packages such as survminer.
  install.packages(missing, repos = repos, dependencies = c("Depends", "Imports", "LinkingTo"))
}

# gtsummary is optional. Current CRAN builds can pull package versions that
# conflict with distribution builds of survminer and knitr, so it is not
# required to reproduce the committed tables.
if (requireNamespace("gtsummary", quietly = TRUE)) {
  message("Optional package gtsummary is available.")
} else {
  message("Optional package gtsummary is not installed. The analysis does not require it.")
}

still_missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing) > 0) {
  stop("Failed to install: ", paste(still_missing, collapse = ", "))
}

message("R package check complete.")
