"""Figure 4: documentation rate by model with cluster bootstrap 95% confidence intervals."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import stats as st


def table(d):
    boot = st.bootstrap(d)
    rows = []
    for ly in ("gene", "snp"):
        for j, m in enumerate(st.MODELS):
            x = d[(d.model == m) & (d.kind == ly)]
            lo, hi = np.nanpercentile(100 * boot[ly][:, j], [2.5, 97.5])
            rows.append({"task_group": ly, "model_id": m, "model": st.LABEL[m], "documented": int(x.documented.sum()), "total": len(x),
                         "rate_pct": 100 * x.documented.mean(), "ci_low_pct": lo, "ci_high_pct": hi})
    return pd.DataFrame(rows)


def draw(T, out):
    sns.set(style="ticks", context="talk")
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "mathtext.fontset": "stix",
                         "figure.facecolor": "#FFFFFF", "axes.facecolor": "#FFFFFF", "savefig.facecolor": "#FFFFFF", "pdf.fonttype": 42})
    gene = T[T.task_group == "gene"].set_index("model_id").rate_pct
    order = sorted(st.MODELS, key=lambda m: gene[m])
    ypos = {m: i for i, m in enumerate(order)}
    style = {"gene": {"color": "#2E6FBB", "offset": -0.18}, "snp": {"color": "#9B59B6", "offset": 0.18}}
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    for t, s_ in style.items():
        s = T[T.task_group == t].set_index("model_id")
        for m in order:
            y, x = ypos[m] + s_["offset"], s.loc[m, "rate_pct"]
            lo, hi = s.loc[m, "ci_low_pct"], s.loc[m, "ci_high_pct"]
            ax.hlines(y, 0, x, colors=s_["color"], alpha=0.35, linewidth=2, zorder=1)
            ax.hlines(y, lo, hi, colors=s_["color"], linewidth=2.2, zorder=2)
            ax.vlines([lo, hi], y - 0.05, y + 0.05, colors=s_["color"], linewidth=2.2, zorder=2)
            ax.text(x, y + 0.14, f"{x:.1f}%", ha="center", va="bottom", fontsize=9, color=s_["color"], zorder=4)
        ax.scatter([s.loc[m, "rate_pct"] for m in order], [ypos[m] + s_["offset"] for m in order], s=120, color=s_["color"],
                   edgecolors="white", linewidths=0.8, label=t, zorder=3)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels([st.LABEL[m] for m in order])
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.55, len(order) - 0.45)
    ax.set_xlabel("Documentation rate (%)")
    ax.set_title("Documentation Rate by Model")
    ax.legend(title="TaskType", loc="center left", bbox_to_anchor=(1.02, 0.5))
    plt.tight_layout()
    fig.savefig(out / "Figure4.png", dpi=300, bbox_inches="tight")
    fig.savefig(out / "Figure4.pdf", bbox_inches="tight")


if __name__ == "__main__":
    st.RESULTS.mkdir(exist_ok=True)
    T = table(st.load())
    T.to_csv(st.RESULTS / "Figure4_values.csv", index=False)
    draw(T, st.RESULTS)
