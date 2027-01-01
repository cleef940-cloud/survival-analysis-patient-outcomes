# Reproduce the survival analysis, Python check, and PDF report.
# Usage: make all

R := Rscript
PY := python3

.PHONY: all packages r python report clean

all: r python report

packages:
	$(R) packages.R
	$(PY) -m pip install -r requirements.txt

r:
	$(R) 01_data_preparation.R
	$(R) 02_exploratory_analysis.R
	$(R) 03_kaplan_meier.R
	$(R) 04_cox_regression.R
	$(R) 05_model_diagnostics.R

python: r
	$(PY) python/06_python_replication.py

report: r
	$(R) -e "rmarkdown::render('research_report.Rmd', output_file = 'research_report.pdf')"

clean:
	rm -rf research_report_files research_report_cache
