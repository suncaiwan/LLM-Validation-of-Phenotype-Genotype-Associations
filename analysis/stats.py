"""Documentation rates, cluster bootstrap confidence intervals and GEE model comparisons."""
import itertools
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.proportion import proportion_confint

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
S1 = ROOT / "data" / "Supplementary_Data_S1.xlsx"
S2 = ROOT / "data" / "Supplementary_Data_S2.xlsx"
RESULTS = ROOT / "results"
SEED, B = 20261022, 2000
MODELS = ["claude-sonnet-4-6", "deepseek-v4-flash", "gemini-3-flash-preview", "gpt-5.5"]
LABEL = {"claude-sonnet-4-6": "Claude Sonnet 4.6", "deepseek-v4-flash": "DeepSeek V4 Flash",
         "gemini-3-flash-preview": "Gemini 3 Flash Preview", "gpt-5.5": "GPT-5.5"}
TASKS = ["phenotype-gene-common", "phenotype-gene-rare", "gene-phenotype", "phenotype-snp-common", "phenotype-snp-rare", "snp-phenotype"]
LAYERS = {"overall": ["gene", "snp"], "gene": ["gene"], "snp": ["snp"]}
PAIRS = list(itertools.combinations(MODELS, 2))
REF = MODELS[0]


def load(s1=S1, s2=S2):
    """Combine Data S1 and S2; a cluster is one input within one task."""
    a, b = pd.read_excel(s1), pd.read_excel(s2)
    a["kind"], b["kind"] = "gene", "snp"
    d = pd.concat([a, b], ignore_index=True).rename(columns={"Model": "model", "Source_Sheet": "task"})
    d["documented"] = d["Evidence_Level"].isin(["Strong", "Moderate"])
    d["dup_within"] = d["Duplicate_within_task"].astype(str).str.upper().eq("TRUE")
    d["dup_cross"] = d["Duplicate_cross_task_sensitivity"].astype(str).str.upper().eq("TRUE")
    raw = np.where(d.task.str.startswith("phenotype"), d["Phenotype"], np.where(d.task == "gene-phenotype", d["Gene"], d["SNP"]))
    d["input"] = pd.Series(raw, index=d.index).astype(str).str.strip().str.lower()
    d["cluster"] = d["task"] + "||" + d["input"]
    assert d.cluster.nunique() == 60, d.cluster.nunique()
    return d


def sub(d, layer):
    return d[d.kind.isin(LAYERS[layer])]


def counts(d):
    g = d.groupby("model").agg(n=("documented", "size"), k=("documented", "sum")).reindex(MODELS)
    lo, hi = proportion_confint(g.k, g.n, method="wilson")
    g["rate"], g["wilson_lo"], g["wilson_hi"] = g.k / g.n, lo, hi
    return g


def chi_overall(g):
    tab = np.array([[g.loc[m, "k"], g.loc[m, "n"] - g.loc[m, "k"]] for m in MODELS])
    c, p, dof, _ = stats.chi2_contingency(tab, correction=False)
    return c, dof, p


def chi_pair(g, a, b):
    tab = np.array([[g.loc[a, "k"], g.loc[a, "n"] - g.loc[a, "k"]], [g.loc[b, "k"], g.loc[b, "n"] - g.loc[b, "k"]]])
    c, p, _, _ = stats.chi2_contingency(tab, correction=False)
    return c, p


def icc_anova(d):
    """One-way ANOVA ICC and mean cluster size."""
    y = d.documented.astype(float).values
    grp = d.cluster.values
    N = len(y)
    s = pd.DataFrame({"y": y, "g": grp}).groupby("g").y.agg(["size", "mean"])
    k = len(s)
    gm = y.mean()
    msb = (s["size"] * (s["mean"] - gm) ** 2).sum() / (k - 1)
    msw = sum(((y[grp == g] - m) ** 2).sum() for g, m in s["mean"].items()) / (N - k)
    n0 = (N - (s["size"] ** 2).sum() / N) / (k - 1)
    return float((msb - msw) / (msb + (n0 - 1) * msw)), float(N / k)


def bootstrap(d):
    """Resample inputs within each task; returns replicate rates per layer and model."""
    arr = {}
    for t in TASKS:
        x = d[d.task == t]
        cl = sorted(x.cluster.unique())
        n, k = np.zeros((len(cl), 4)), np.zeros((len(cl), 4))
        for i, c in enumerate(cl):
            y = x[x.cluster == c]
            for j, m in enumerate(MODELS):
                z = y[y.model == m]
                n[i, j], k[i, j] = len(z), z.documented.sum()
        arr[t] = (n, k)
    rng = np.random.default_rng(SEED)
    tl = {"overall": TASKS, "gene": TASKS[:3], "snp": TASKS[3:]}
    N = {ly: np.zeros((B, 4)) for ly in tl}
    K = {ly: np.zeros((B, 4)) for ly in tl}
    for t in TASKS:
        n, k = arr[t]
        idx = rng.integers(0, len(n), size=(B, len(n)))
        for ly, ts in tl.items():
            if t in ts:
                N[ly] += n[idx].sum(1)
                K[ly] += k[idx].sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return {ly: K[ly] / N[ly] for ly in tl}


def gee(d, corr="independence", cov="bias_reduced", adjust_task=False):
    """Logistic GEE with clusters defined by task and input; overall Wald test and Bonferroni pairwise odds ratios."""
    x = d.copy()
    x["y"] = x.documented.astype(int)
    f = f"y ~ C(model, Treatment('{REF}'))" + (" + C(task)" if adjust_task else "")
    cs = sm.cov_struct.Independence() if corr == "independence" else sm.cov_struct.Exchangeable()
    r = smf.gee(f, groups="cluster", data=x, family=sm.families.Binomial(), cov_struct=cs).fit(cov_type=cov, maxiter=200)
    names = list(r.params.index)
    pos = {m: (None if m == REF else [i for i, nm in enumerate(names) if f"T.{m}]" in nm][0]) for m in MODELS}
    V, b = r.cov_params().values, r.params.values
    ci = [pos[m] for m in MODELS if pos[m] is not None]
    R = np.zeros((len(ci), len(names)))
    for i, c in enumerate(ci):
        R[i, c] = 1
    w = r.wald_test(R, scalar=True)
    out = {"wald_chi2": float(w.statistic), "wald_df": len(ci), "wald_p": float(w.pvalue),
           "rho": float(r.cov_struct.dep_params) if corr == "exchangeable" else None, "pairs": []}
    for a, c2 in PAIRS:
        L = np.zeros(len(names))
        if pos[a] is not None:
            L[pos[a]] += 1
        if pos[c2] is not None:
            L[pos[c2]] -= 1
        est, se = float(L @ b), float(np.sqrt(L @ V @ L))
        p = 2 * stats.norm.sf(abs(est / se)) if se > 0 else float("nan")
        out["pairs"].append({"OR": np.exp(est), "lo": np.exp(est - 1.96 * se), "hi": np.exp(est + 1.96 * se), "p": p, "p_bonf": min(1.0, p * 6)})
    return out


def analyse(d):
    """Return rates, overall tests and pairwise comparisons for all, gene and SNP tasks."""
    dd = d[~d.dup_within]
    boot = bootstrap(d)
    rowsA, rowsB, rowsC = [], [], []
    for ly in LAYERS:
        x, xd = sub(d, ly), sub(dd, ly)
        g = counts(x)
        icc, msize = icc_anova(x)
        br = boot[ly]
        for j, m in enumerate(MODELS):
            p = g.loc[m, "rate"]
            nse = np.sqrt(p * (1 - p) / g.loc[m, "n"])
            cse = float(np.nanstd(br[:, j], ddof=1))
            rowsA.append({"layer": ly, "model": LABEL[m], "documented": int(g.loc[m, "k"]), "total": int(g.loc[m, "n"]), "rate_pct": 100 * p,
                          "wilson_lo_pct": 100 * g.loc[m, "wilson_lo"], "wilson_hi_pct": 100 * g.loc[m, "wilson_hi"],
                          "boot_lo_pct": 100 * np.nanpercentile(br[:, j], 2.5), "boot_hi_pct": 100 * np.nanpercentile(br[:, j], 97.5),
                          "ICC": icc, "mean_cluster_size": msize, "naive_SE_pct": 100 * nse, "cluster_SE_pct": 100 * cse, "variance_inflation": (cse / nse) ** 2})
        G = {"ind_br": gee(x), "ind_rob": gee(x, cov="robust"), "exch_br": gee(x, "exchangeable"),
             "dedup_ind_br": gee(xd), "task_ind_br": gee(x, adjust_task=True)}
        c, dof, pp = chi_overall(g)
        rowsB.append({"layer": ly, "n_rows": len(x), "naive_chi2": c, "naive_df": dof, "naive_p": pp,
                      "gee_ind_wald": G["ind_br"]["wald_chi2"], "gee_ind_p": G["ind_br"]["wald_p"],
                      "gee_robust_wald": G["ind_rob"]["wald_chi2"], "gee_robust_p": G["ind_rob"]["wald_p"],
                      "gee_exch_wald": G["exch_br"]["wald_chi2"], "gee_exch_p": G["exch_br"]["wald_p"], "gee_exch_rho": G["exch_br"]["rho"],
                      "dedup_gee_wald": G["dedup_ind_br"]["wald_chi2"], "dedup_gee_p": G["dedup_ind_br"]["wald_p"],
                      "task_adj_gee_wald": G["task_ind_br"]["wald_chi2"], "task_adj_gee_p": G["task_ind_br"]["wald_p"]})
        for i, (a, b2) in enumerate(PAIRS):
            _, cp = chi_pair(g, a, b2)
            ia, ib = MODELS.index(a), MODELS.index(b2)
            dlo, dhi = np.nanpercentile(br[:, ia] - br[:, ib], [2.5, 97.5])
            gi, ge, gdp, gt, gr = (G[k]["pairs"][i] for k in ("ind_br", "exch_br", "dedup_ind_br", "task_ind_br", "ind_rob"))
            rowsC.append({"layer": ly, "comparison": f"{LABEL[a]} vs {LABEL[b2]}", "rate_diff_pp": 100 * (g.loc[a, "rate"] - g.loc[b2, "rate"]),
                          "boot_diff_lo_pp": 100 * dlo, "boot_diff_hi_pp": 100 * dhi, "naive_p_bonf": min(1, cp * 6),
                          "ind_OR": gi["OR"], "ind_lo": gi["lo"], "ind_hi": gi["hi"], "ind_p_bonf": gi["p_bonf"], "robust_p_bonf": gr["p_bonf"],
                          "exch_OR": ge["OR"], "exch_lo": ge["lo"], "exch_hi": ge["hi"], "exch_p_bonf": ge["p_bonf"],
                          "dedup_OR": gdp["OR"], "dedup_lo": gdp["lo"], "dedup_hi": gdp["hi"], "dedup_p_bonf": gdp["p_bonf"],
                          "task_OR": gt["OR"], "task_lo": gt["lo"], "task_hi": gt["hi"], "task_p_bonf": gt["p_bonf"]})
    return pd.DataFrame(rowsA), pd.DataFrame(rowsB), pd.DataFrame(rowsC)
