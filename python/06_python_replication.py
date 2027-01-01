#!/usr/bin/env python3
"""
Python replication of the Kaplan-Meier and Cox analyses.

Uses lifelines on the prepared analysis files written by 01_data_preparation.R.
Results are compared with the R outputs so that cross-language agreement can
be checked. Small numerical differences can arise from tie handling, variance
estimators, and confidence-interval methods; the direction and size of the
estimates should agree.

Run from the repository root after the R scripts:
    python3 python/06_python_replication.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines.utils import median_survival_times


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "outputs" / "tables"
FIGURES = ROOT / "outputs" / "figures"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)


def load_analysis() -> pd.DataFrame:
    path = DATA / "lung_analysis.csv"
    if not path.exists():
        raise SystemExit("Run 01_data_preparation.R before the Python replication.")
    df = pd.read_csv(path)
    # Confirm the source coding before analysis.
    if not set(df["status"].dropna().unique()).issubset({1, 2}):
        raise SystemExit("Unexpected status coding; expected 1 = censored, 2 = dead.")
    df["event"] = (df["status"] == 2).astype(int)
    return df


def km_median_table(df: pd.DataFrame, group_col: str | None = None) -> pd.DataFrame:
    rows = []
    if group_col is None:
        groups = [("Overall", df)]
    else:
        groups = [(str(name), g) for name, g in df.groupby(group_col, observed=True)]

    for name, g in groups:
        km = KaplanMeierFitter()
        km.fit(g["time"], event_observed=g["event"], label=name)
        median = float(km.median_survival_time_)
        ci = median_survival_times(km.confidence_interval_)
        # median_survival_times returns a one-row frame indexed by 0.5
        lower = float(ci.iloc[0, 0])
        upper = float(ci.iloc[0, 1])
        rows.append(
            {
                "group": name,
                "n": int(len(g)),
                "events": int(g["event"].sum()),
                "median_days": median,
                "median_lcl": lower,
                "median_ucl": upper,
                "surv_365": float(km.predict(365)),
            }
        )
    return pd.DataFrame(rows)


def plot_km(df: pd.DataFrame, group_col: str | None, filename: str, title: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 5.2))
    if group_col is None:
        km = KaplanMeierFitter()
        km.fit(df["time"], event_observed=df["event"], label="Overall")
        km.plot_survival_function(ax=ax, ci_show=True, color="#333333")
    else:
        palette = {
            "Male": "#0072B2",
            "Female": "#D55E00",
            "ECOG 0": "#009E73",
            "ECOG 1": "#0072B2",
            "ECOG 2+": "#D55E00",
            "<60 years": "#009E73",
            "60-69 years": "#0072B2",
            ">=70 years": "#D55E00",
        }
        for name, g in df.groupby(group_col, observed=True):
            km = KaplanMeierFitter()
            km.fit(g["time"], event_observed=g["event"], label=str(name))
            km.plot_survival_function(ax=ax, ci_show=True, color=palette.get(str(name)))
    ax.set_ylim(0, 1)
    ax.set_xlabel("Days since study entry")
    ax.set_ylabel("Estimated survival probability")
    ax.set_title(title)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES / filename, dpi=150)
    plt.close(fig)


def fit_cox(df: pd.DataFrame) -> tuple[CoxPHFitter, pd.DataFrame]:
    model_df = df.loc[df["complete_primary_cox"]].copy()
    model_df["age_10"] = model_df["age"] / 10.0
    model_df["wt_loss_5"] = model_df["wt.loss"] / 5.0
    model_df["female"] = (model_df["sex"] == 2).astype(int)
    model_df["ecog_1"] = (model_df["ecog_group"] == "ECOG 1").astype(int)
    model_df["ecog_2plus"] = (model_df["ecog_group"] == "ECOG 2+").astype(int)

    cols = ["time", "event", "age_10", "female", "ecog_1", "ecog_2plus", "wt_loss_5"]
    cph = CoxPHFitter()
    # Efron tie handling matches survival::coxph default.
    cph.fit(model_df[cols], duration_col="time", event_col="event", show_progress=False)
    summary = cph.summary.reset_index().rename(columns={"covariate": "term"})
    keep = [
        "term",
        "coef",
        "exp(coef)",
        "exp(coef) lower 95%",
        "exp(coef) upper 95%",
        "p",
    ]
    out = summary[keep].rename(
        columns={
            "exp(coef)": "hr",
            "exp(coef) lower 95%": "conf_low",
            "exp(coef) upper 95%": "conf_high",
            "p": "p_value",
        }
    )
    out.insert(0, "n", int(cph._n_examples))
    out.insert(1, "n_events", int(model_df["event"].sum()))
    out["concordance"] = float(cph.concordance_index_)
    return cph, out


def compare_with_r(py_km: pd.DataFrame, py_cox: pd.DataFrame) -> pd.DataFrame:
    rows = []
    r_km_path = TABLES / "km_overall_summary.csv"
    r_cox_path = TABLES / "cox_multivariable.csv"
    if r_km_path.exists():
        r_km = pd.read_csv(r_km_path)
        rows.append(
            {
                "quantity": "Overall median survival (days)",
                "r_value": float(r_km.loc[0, "median_days"]),
                "python_value": float(py_km.loc[0, "median_days"]),
            }
        )
        rows.append(
            {
                "quantity": "Overall 365-day survival probability",
                "r_value": float(r_km.loc[0, "surv_365"]),
                "python_value": float(py_km.loc[0, "surv_365"]),
            }
        )
    if r_cox_path.exists():
        r_cox = pd.read_csv(r_cox_path)
        term_map = {
            "age_10": "age_10",
            "sex_labelFemale": "female",
            "ecog_groupECOG 1": "ecog_1",
            "ecog_groupECOG 2+": "ecog_2plus",
            "wt_loss_5": "wt_loss_5",
        }
        for r_term, py_term in term_map.items():
            r_hr = float(r_cox.loc[r_cox["term"] == r_term, "hr"].iloc[0])
            py_hr = float(py_cox.loc[py_cox["term"] == py_term, "hr"].iloc[0])
            rows.append(
                {
                    "quantity": f"Cox HR: {r_term}",
                    "r_value": r_hr,
                    "python_value": py_hr,
                }
            )
    comp = pd.DataFrame(rows)
    if not comp.empty:
        comp["absolute_difference"] = (comp["r_value"] - comp["python_value"]).abs()
        comp["relative_difference"] = comp["absolute_difference"] / comp["r_value"].abs()
    return comp


def main() -> None:
    df = load_analysis()

    overall = km_median_table(df)
    by_sex = km_median_table(df, "sex_label")
    by_ecog = km_median_table(df.dropna(subset=["ecog_group"]), "ecog_group")
    by_age = km_median_table(df, "age_group")

    overall.to_csv(TABLES / "python_km_overall.csv", index=False)
    by_sex.to_csv(TABLES / "python_km_by_sex.csv", index=False)
    by_ecog.to_csv(TABLES / "python_km_by_ecog.csv", index=False)
    by_age.to_csv(TABLES / "python_km_by_age.csv", index=False)

    plot_km(df, None, "python_km_overall.png", "Python lifelines: overall survival")
    plot_km(df, "sex_label", "python_km_by_sex.png", "Python lifelines: survival by sex")
    plot_km(
        df.dropna(subset=["ecog_group"]),
        "ecog_group",
        "python_km_by_ecog.png",
        "Python lifelines: survival by ECOG",
    )

    sex_groups = [g for _, g in df.groupby("sex_label")]
    lr_sex = logrank_test(
        sex_groups[0]["time"],
        sex_groups[1]["time"],
        event_observed_A=sex_groups[0]["event"],
        event_observed_B=sex_groups[1]["event"],
    )
    ecog_df = df.dropna(subset=["ecog_group"])
    lr_ecog = multivariate_logrank_test(ecog_df["time"], ecog_df["ecog_group"], ecog_df["event"])
    lr_age = multivariate_logrank_test(df["time"], df["age_group"], df["event"])

    logrank = pd.DataFrame(
        [
            {"comparison": "Sex", "test_statistic": float(lr_sex.test_statistic), "p_value": float(lr_sex.p_value)},
            {"comparison": "ECOG group", "test_statistic": float(lr_ecog.test_statistic), "p_value": float(lr_ecog.p_value)},
            {"comparison": "Age group", "test_statistic": float(lr_age.test_statistic), "p_value": float(lr_age.p_value)},
        ]
    )
    logrank.to_csv(TABLES / "python_logrank_tests.csv", index=False)

    cph, cox_table = fit_cox(df)
    cox_table.to_csv(TABLES / "python_cox_multivariable.csv", index=False)

    # Proportional hazards check in lifelines, using the same complete-case design.
    model_df = df.loc[df["complete_primary_cox"]].copy()
    model_df["age_10"] = model_df["age"] / 10.0
    model_df["wt_loss_5"] = model_df["wt.loss"] / 5.0
    model_df["female"] = (model_df["sex"] == 2).astype(int)
    model_df["ecog_1"] = (model_df["ecog_group"] == "ECOG 1").astype(int)
    model_df["ecog_2plus"] = (model_df["ecog_group"] == "ECOG 2+").astype(int)
    ph_cols = ["time", "event", "age_10", "female", "ecog_1", "ecog_2plus", "wt_loss_5"]
    ph = cph.check_assumptions(model_df[ph_cols], p_value_threshold=0.05, show_plots=False)
    # check_assumptions prints advice and returns a list of failed tests.
    pd.DataFrame({"note": ["See printed lifelines proportional-hazards advice in the run log."]}).to_csv(
        TABLES / "python_ph_check_note.csv", index=False
    )

    comparison = compare_with_r(overall, cox_table)
    comparison.to_csv(TABLES / "python_r_comparison.csv", index=False)

    print("Python overall KM:")
    print(overall.to_string(index=False))
    print("\nPython Cox model:")
    print(cox_table.to_string(index=False))
    print("\nLog-rank tests:")
    print(logrank.to_string(index=False))
    if not comparison.empty:
        print("\nAgreement with R:")
        print(comparison.to_string(index=False))
        max_rel = float(comparison["relative_difference"].max())
        if max_rel > 0.05:
            print(f"WARNING: largest relative difference versus R is {max_rel:.3%}")
        else:
            print(f"Largest relative difference versus R: {max_rel:.3%}")
    print("Python replication complete.")
    # Keep a reference so linters do not treat the PH check as unused.
    _ = ph


if __name__ == "__main__":
    main()
