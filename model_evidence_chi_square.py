#!/usr/bin/env python3
"""
Chi-square tests for model differences in clinical support (Strong+Moderate vs Weak+None).

Data source: Table 2 in
  LLM_CODE_ai_verified_4_11_both_verified_and_newfile_3_rate.ipynb
  (all_df.groupby(["Model", "TaskType", "Evidence_Level"]).size())

Counts were taken from the notebook's saved execution output (2026 run).
Re-run the structured-analytics cell after regenerating verified workbooks to refresh.
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency

# --- Table 2 counts (Model, TaskType, Evidence_Level, Count) -----------------
TABLE2_ROWS = [
    ("claude-sonnet-4-6", "gene", "Strong", 48),
    ("claude-sonnet-4-6", "gene", "Moderate", 572),
    ("claude-sonnet-4-6", "gene", "Weak", 62),
    ("claude-sonnet-4-6", "gene", "None", 197),
    ("claude-sonnet-4-6", "gene", "Not_Found", 10),
    ("claude-sonnet-4-6", "snp", "Moderate", 115),
    ("claude-sonnet-4-6", "snp", "Weak", 6),
    ("claude-sonnet-4-6", "snp", "None", 84),
    ("claude-sonnet-4-6", "snp", "Not_Found", 5),
    ("deepseek-v4-flash", "gene", "Strong", 25),
    ("deepseek-v4-flash", "gene", "Moderate", 174),
    ("deepseek-v4-flash", "gene", "Weak", 16),
    ("deepseek-v4-flash", "gene", "None", 37),
    ("deepseek-v4-flash", "gene", "Not_Found", 3),
    ("deepseek-v4-flash", "snp", "Moderate", 101),
    ("deepseek-v4-flash", "snp", "Weak", 15),
    ("deepseek-v4-flash", "snp", "None", 161),
    ("deepseek-v4-flash", "snp", "Not_Found", 9),
    ("gemini-3-flash-preview", "gene", "Strong", 47),
    ("gemini-3-flash-preview", "gene", "Moderate", 451),
    ("gemini-3-flash-preview", "gene", "Weak", 45),
    ("gemini-3-flash-preview", "gene", "None", 146),
    ("gemini-3-flash-preview", "gene", "Not_Found", 6),
    ("gemini-3-flash-preview", "snp", "Moderate", 102),
    ("gemini-3-flash-preview", "snp", "Weak", 4),
    ("gemini-3-flash-preview", "snp", "None", 275),
    ("gemini-3-flash-preview", "snp", "Not_Found", 3),
    ("gpt-5.5", "gene", "Strong", 49),
    ("gpt-5.5", "gene", "Moderate", 770),
    ("gpt-5.5", "gene", "Weak", 67),
    ("gpt-5.5", "gene", "None", 318),
    ("gpt-5.5", "gene", "Not_Found", 8),
    ("gpt-5.5", "snp", "Moderate", 131),
    ("gpt-5.5", "snp", "Weak", 8),
    ("gpt-5.5", "snp", "None", 125),
    ("gpt-5.5", "snp", "Not_Found", 1),
]

MODEL_ORDER = [
    "claude-sonnet-4-6",
    "gpt-5.5",
    "gemini-3-flash-preview",
    "deepseek-v4-flash",
]

MODEL_LABEL = {
    "claude-sonnet-4-6": "Claude Sonnet 4.6",
    "gpt-5.5": "GPT-5.5",
    "gemini-3-flash-preview": "Gemini 3 Flash Preview",
    "deepseek-v4-flash": "DeepSeek V4 Flash",
}

DOCUMENTED = {"Strong", "Moderate"}
UNDOCUMENTED = {"Weak", "None"}
BONFERRONI_PAIRS = 6
ALPHA = 0.05
BONF_THRESHOLD = ALPHA / BONFERRONI_PAIRS

OUT_DIR = Path(__file__).resolve().parent


def load_table2() -> pd.DataFrame:
    df = pd.DataFrame(TABLE2_ROWS, columns=["Model", "TaskType", "Evidence_Level", "Count"])
    return df


def contingency_by_model(df: pd.DataFrame, task_type: str | None = None) -> pd.DataFrame:
    sub = df if task_type is None else df[df["TaskType"] == task_type]
    rows = []
    for model in MODEL_ORDER:
        m = sub[sub["Model"] == model]
        doc = int(m[m["Evidence_Level"].isin(DOCUMENTED)]["Count"].sum())
        undoc = int(m[m["Evidence_Level"].isin(UNDOCUMENTED)]["Count"].sum())
        not_found = int(m[m["Evidence_Level"] == "Not_Found"]["Count"].sum())
        total = doc + undoc + not_found
        rows.append(
            {
                "Model": model,
                "Model_label": MODEL_LABEL[model],
                "documented": doc,
                "undocumented": undoc,
                "not_found": not_found,
                "total": total,
                "pct_documented": 100.0 * doc / (doc + undoc) if (doc + undoc) else np.nan,
            }
        )
    return pd.DataFrame(rows)


def chi_square_2x2(a_doc: int, a_undoc: int, b_doc: int, b_undoc: int) -> dict:
    table = np.array([[a_doc, a_undoc], [b_doc, b_undoc]])
    chi2, p, dof, expected = chi2_contingency(table)
    return {
        "chi2": chi2,
        "df": int(dof),
        "p": p,
        "expected": expected,
        "table": table,
    }


def overall_test(ct: pd.DataFrame) -> dict:
    table = ct[["documented", "undocumented"]].to_numpy()
    chi2, p, dof, expected = chi2_contingency(table)
    return {"chi2": chi2, "df": int(dof), "p": p, "expected": expected, "table": table}


def pairwise_tests(ct: pd.DataFrame) -> pd.DataFrame:
    records = []
    for m1, m2 in itertools.combinations(MODEL_ORDER, 2):
        r1 = ct[ct["Model"] == m1].iloc[0]
        r2 = ct[ct["Model"] == m2].iloc[0]
        res = chi_square_2x2(
            int(r1["documented"]),
            int(r1["undocumented"]),
            int(r2["documented"]),
            int(r2["undocumented"]),
        )
        records.append(
            {
                "comparison": f"{MODEL_LABEL[m1]} vs {MODEL_LABEL[m2]}",
                "model_a": m1,
                "model_b": m2,
                "chi2": res["chi2"],
                "df": res["df"],
                "p": res["p"],
                "p_bonferroni": min(1.0, res["p"] * BONFERRONI_PAIRS),
                "significant_bonferroni": res["p"] < BONF_THRESHOLD,
            }
        )
    return pd.DataFrame(records)


def format_results(
    subset_name: str,
    ct: pd.DataFrame,
    overall: dict,
    pairs: pd.DataFrame,
) -> str:
    lines = [
        f"## Chi-square: {subset_name}",
        "",
        "### Contingency table (documented = Strong+Moderate; undocumented = Weak+None)",
        "",
        ct[
            ["Model_label", "documented", "undocumented", "not_found", "total", "pct_documented"]
        ].to_markdown(index=False, floatfmt=".2f"),
        "",
        f"**Overall {overall['df']}×2 test:** χ² = {overall['chi2']:.4f}, df = {overall['df']}, "
        f"p = {overall['p']:.4e}",
        "",
        f"**Pairwise tests** (Bonferroni α = {ALPHA}/{BONFERRONI_PAIRS} = {BONF_THRESHOLD:.4f}):",
        "",
        pairs[
            ["comparison", "chi2", "df", "p", "p_bonferroni", "significant_bonferroni"]
        ].to_markdown(index=False, floatfmt=(".4f", ".0f", ".4e", ".4e", ".4e", "")),
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    df = load_table2()
    df.to_csv(OUT_DIR / "table2_evidence_counts_source.csv", index=False)

    report_parts = [
        "# Model evidence chi-square tests",
        "",
        "Source: `LLM_CODE_ai_verified_4_11_both_verified_and_newfile_3_rate.ipynb` Table 2.",
        "Not_Found rows are excluded from documented/undocumented columns but listed for reference.",
        "",
    ]

    for subset_name, task in [
        ("All relations (gene + SNP)", None),
        ("Gene relations only", "gene"),
        ("SNP relations only", "snp"),
    ]:
        ct = contingency_by_model(df, task_type=task)
        ct.to_csv(
            OUT_DIR / f"contingency_{subset_name.lower().replace(' ', '_').replace('(', '').replace(')', '')}.csv",
            index=False,
        )
        overall = overall_test(ct)
        pairs = pairwise_tests(ct)
        pairs.to_csv(
            OUT_DIR
            / f"pairwise_chi_square_{subset_name.lower().replace(' ', '_').replace('(', '').replace(')', '')}.csv",
            index=False,
        )
        report_parts.append(format_results(subset_name, ct, overall, pairs))

    report_path = OUT_DIR / "model_evidence_chi_square_report.md"
    report_path.write_text("\n".join(report_parts), encoding="utf-8")

    # Paper-style pairwise table (all relations)
    ct_all = contingency_by_model(df)
    pairs_all = pairwise_tests(ct_all)
    paper_tbl = pairs_all.copy()
    paper_tbl["Significant?"] = paper_tbl["significant_bonferroni"].map({True: "Yes", False: "No"})
    paper_tbl = paper_tbl.rename(
        columns={
            "comparison": "Comparison",
            "chi2": "χ²",
            "df": "df",
            "p": "p value",
            "p_bonferroni": "Bonferroni-corrected p",
        }
    )
    paper_tbl[["Comparison", "χ²", "df", "p value", "Bonferroni-corrected p", "Significant?"]].to_csv(
        OUT_DIR / "table_pairwise_chi_square_paper.csv",
        index=False,
    )

    print(report_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
