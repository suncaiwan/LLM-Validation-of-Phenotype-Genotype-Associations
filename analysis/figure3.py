"""Figure 3: association categories by model and evidence mix among matched associations."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

import stats as st  # noqa: E402

triple_order = ["Matched", "Not_Found", "Unmatched"]
_matched_level_order = ["Strong", "Moderate", "Weak"]


def load(s1, s2):
    a, b = pd.read_excel(s1), pd.read_excel(s2)
    a["TaskType"], b["TaskType"] = "gene", "snp"
    d = pd.concat([a, b], ignore_index=True)
    d["Evidence_Level"] = d["Evidence_Level"].fillna("None").astype(str).str.strip()
    d.loc[d["Evidence_Level"].isin(["", "NA", "nan", "NaN"]), "Evidence_Level"] = "None"
    d["Model"] = d["Model"].fillna("NA").astype(str)
    d["Triple_Category"] = d["Triple_Category"].fillna("").astype(str).str.strip()
    assert d.Triple_Category.isin(triple_order).all(), d.Triple_Category.value_counts()
    want = np.where(d.Evidence_Level == "Not_Found", "Not_Found", np.where(d.Evidence_Level == "None", "Unmatched", "Matched"))
    assert (d.Triple_Category == want).all(), "Triple_Category disagrees with Evidence_Level"
    return d


def draw(all_df, out):
    plt.rcdefaults()
    _matched_df = all_df.loc[all_df["Triple_Category"] == "Matched"].copy()

    fig, axes = plt.subplots(1, 2, figsize=(18, 5.5))

    _model_order = (
        all_df["Model"].astype(str).str.strip().value_counts().index.tolist()
    )
    _model_triple_counts = pd.crosstab(all_df["Model"], all_df["Triple_Category"]).reindex(
        index=_model_order,
        columns=triple_order,
        fill_value=0,
    )
    _x = np.arange(len(_model_triple_counts.index))
    _bottom = np.zeros(len(_model_triple_counts.index), dtype=float)

    _plot_order = ["Matched", "Unmatched", "Not_Found"]
    _display_label = {"Matched": "Matched", "Unmatched": "Unmatched", "Not_Found": "Not Found"}
    _color_map = dict(zip(triple_order, sns.color_palette("deep", n_colors=len(triple_order))))
    for cat in _plot_order:
        _vals = _model_triple_counts[cat].astype(float).to_numpy()
        axes[0].bar(
            _x,
            _vals,
            bottom=_bottom,
            label=_display_label[cat],
            color=_color_map[cat],
            width=0.55,
            linewidth=0.8,
            edgecolor="0.25",
        )
        _bottom += _vals

    axes[0].set_title("Triple Category Counts by Model (Stacked)")
    axes[0].set_xlabel("Model")
    axes[0].set_ylabel("Count")
    axes[0].set_xticks(_x)
    axes[0].set_xticklabels(list(_model_triple_counts.index), rotation=20, ha="right")
    axes[0].legend(title="Triple Category", bbox_to_anchor=(1.02, 1), loc="upper left")

    evm_plot = _matched_df["Evidence_Level"].fillna("None").astype(str).str.strip()
    evm_plot = evm_plot.replace({"": "None", "NA": "None", "nan": "None", "NaN": "None"})

    _matched_model_order = (
        _matched_df["Model"].astype(str).str.strip().value_counts().index.tolist()
    )
    plot_m = pd.crosstab(_matched_df["Model"], evm_plot).reindex(
        index=_matched_model_order,
        columns=_matched_level_order,
        fill_value=0,
    )
    plot_m_pct = plot_m.div(plot_m.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100

    bottom = np.zeros(len(plot_m_pct))
    for lvl in _matched_level_order:
        vals = plot_m_pct[lvl].values if lvl in plot_m_pct.columns else np.zeros(len(plot_m_pct))
        axes[1].bar(range(len(plot_m_pct)), vals, bottom=bottom, label=lvl)
        bottom += vals

    axes[1].set_title("Among Matched: Strong / Moderate / Weak % Within Each Model")
    axes[1].set_ylabel("Percentage (%)")
    axes[1].set_xlabel("Model")
    axes[1].set_xticks(range(len(plot_m_pct)))
    axes[1].set_xticklabels(list(plot_m_pct.index), rotation=20, ha="right")
    axes[1].legend(title="Evidence Level", bbox_to_anchor=(1.02, 1), loc="upper left")

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"Figure3.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    v = _model_triple_counts.copy()
    v["Total"] = v.sum(axis=1)
    for lvl in _matched_level_order:
        v[f"Matched {lvl}"] = plot_m[lvl]
        v[f"Matched {lvl} %"] = plot_m_pct[lvl].round(2)
    return v


if __name__ == "__main__":
    st.RESULTS.mkdir(exist_ok=True)
    draw(load(st.S1, st.S2), st.RESULTS).to_csv(st.RESULTS / "Figure3_values.csv")
