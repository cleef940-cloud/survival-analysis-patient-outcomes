#!/usr/bin/env bash
# Run the full analysis pipeline from the repository root.
set -euo pipefail

cd "$(dirname "$0")"

echo "Checking R packages..."
Rscript packages.R

echo "Running R analysis scripts..."
Rscript 01_data_preparation.R
Rscript 02_exploratory_analysis.R
Rscript 03_kaplan_meier.R
Rscript 04_cox_regression.R
Rscript 05_model_diagnostics.R

echo "Running Python replication..."
python3 python/06_python_replication.py

echo "Rendering research_report.pdf..."
Rscript -e "rmarkdown::render('research_report.Rmd', output_file = 'research_report.pdf')"

echo "Pipeline complete."
