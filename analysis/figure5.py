"""Figure 5: contribution of GWAS Catalog and OMIM evidence within each evidence level."""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import stats as st  # noqa: E402

sys.path.insert(0, str(st.ROOT))
from pipeline.plot_style import use_transparent_plots  # noqa: E402

level_order = ["Not_Found", "Strong", "Moderate", "Weak", "None"]
contrib_order = ["gwas_only", "omim_only", "both", "both_zero"]


def load(s1, s2):
    all_df = pd.concat([pd.read_excel(s1), pd.read_excel(s2)], ignore_index=True)
    for c in ["Evidence_Level", "GWAS_Support", "OMIM_Match"]:
        all_df[c] = all_df[c].fillna("None").astype(str).str.strip()
        all_df.loc[all_df[c].isin(["", "NA", "nan", "NaN"]), c] = "None"
    all_df["OMIM_Match"] = all_df["OMIM_Match"].replace({"High": "Strong", "Low": "Weak"})
    gwas_score_map = {"Strong": 2, "Weak": 1, "None": 0}
    omim_score_map = {"Strong": 2, "Weak": 1, "None": 0}
    all_df["gwas_score"] = all_df["GWAS_Support"].map(gwas_score_map).fillna(0)
    all_df["omim_score"] = all_df["OMIM_Match"].map(omim_score_map).fillna(0)
    conditions = [
        (all_df["gwas_score"] == 0) & (all_df["omim_score"] == 0),
        (all_df["gwas_score"] > 0) & (all_df["omim_score"] > 0),
        (all_df["gwas_score"] > 0) & (all_df["omim_score"] == 0),
        (all_df["gwas_score"] == 0) & (all_df["omim_score"] > 0),
    ]
    all_df["contrib_class"] = np.select(conditions, ["both_zero", "both", "gwas_only", "omim_only"], default="both_zero")
    return all_df


def table(all_df):
    contrib = all_df.groupby(["Evidence_Level", "contrib_class"], dropna=False).size().reset_index(name="Count")
    contrib = contrib[contrib["Evidence_Level"].isin(level_order)].copy()
    full_grid = pd.MultiIndex.from_product([level_order, contrib_order], names=["Evidence_Level", "contrib_class"]).to_frame(index=False)
    contrib = full_grid.merge(contrib, on=["Evidence_Level", "contrib_class"], how="left")
    contrib["Count"] = contrib["Count"].fillna(0)
    contrib["Total"] = contrib.groupby("Evidence_Level")["Count"].transform("sum")
    contrib["Pct"] = (contrib["Count"] / contrib["Total"].replace(0, np.nan) * 100).fillna(0)
    return contrib


def draw(contrib, out):
    use_transparent_plots(context="talk")
    pivot_contrib = contrib.pivot(index="Evidence_Level", columns="contrib_class", values="Pct").reindex(
        index=level_order, columns=contrib_order, fill_value=0)
    fig, ax = plt.subplots(figsize=(11, 5.5))
    _contrib_display = {"gwas_only": "GWAS only", "omim_only": "OMIM only", "both": "Both", "both_zero": "Both zero"}
    _level_display = {"Not_Found": "Not Found", "Strong": "Strong", "Moderate": "Moderate", "Weak": "Weak", "None": "None"}
    bottom = np.zeros(len(pivot_contrib))
    _x_labels = [_level_display[lvl] for lvl in pivot_contrib.index]
    for c in contrib_order:
        vals = pivot_contrib[c].values
        ax.bar(_x_labels, vals, bottom=bottom, label=_contrib_display[c])
        bottom += vals
    ax.set_ylim(0, 100)
    ax.set_title("GWAS vs OMIM contribution rate within each Evidence Level")
    ax.set_xlabel("Evidence Level")
    ax.set_ylabel("Percentage (%)")
    ax.legend(title="Contribution class", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"Figure5.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    st.RESULTS.mkdir(exist_ok=True)
    C = table(load(st.S1, st.S2))
    C.to_csv(st.RESULTS / "Figure5_values.csv", index=False)
    draw(C, st.RESULTS)
