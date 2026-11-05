"""Write Table 3 values and Supplementary Tables S5 and S6 to results/."""
import numpy as np
import pandas as pd

import stats as st

LAYER_NAME = {"overall": "All tasks", "gene": "Gene tasks", "snp": "SNP tasks"}


def ci(r, lo, hi, d=1):
    return f"{r:.{d}f} ({lo:.{d}f} to {hi:.{d}f})"


def fp(p):
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def wald(w, p):
    return f"{w:.2f} ({fp(p)})"


def orci(o, lo, hi):
    return f"{o:.2f} ({lo:.2f} to {hi:.2f})"


def s5(d):
    """Documentation rates before and after removing duplicates."""
    versions = [("All associations", d), ("Within-task duplicates removed", d[~d.dup_within]),
                ("Forward and reverse duplicates also removed", d[~d.dup_cross])]
    rows = []
    for ly in st.LAYERS:
        boots = [st.bootstrap(x)[ly] for _, x in versions]
        for j, m in enumerate(st.MODELS):
            row = {"Task type": LAYER_NAME[ly], "Model": st.LABEL[m]}
            for (lab, x), bt in zip(versions, boots):
                z = st.sub(x, ly)
                z = z[z.model == m]
                lo, hi = np.nanpercentile(bt[:, j], [2.5, 97.5]) * 100
                row[f"{lab}: documented/total"] = f"{int(z.documented.sum())}/{len(z)}"
                row[f"{lab}: rate, % (95% CI)"] = ci(100 * z.documented.mean(), lo, hi)
            rows.append(row)
        row = {"Task type": LAYER_NAME[ly], "Model": "Difference across models"}
        for lab, x in versions:
            g = st.gee(st.sub(x, ly))
            row[f"{lab}: documented/total"] = f"Wald χ²(3) = {g['wald_chi2']:.2f}"
            row[f"{lab}: rate, % (95% CI)"] = f"P = {fp(g['wald_p'])}" if g["wald_p"] >= 0.001 else "P < 0.001"
        rows.append(row)
    return pd.DataFrame(rows)


def s6(A, Bt, C):
    """Naive and cluster-aware estimates with sensitivity analyses."""
    a = pd.DataFrame({
        "Task type": A.layer.map(LAYER_NAME), "Model": A.model,
        "Documented/total": [f"{k}/{n}" for k, n in zip(A.documented, A.total)],
        "Rate, %": A.rate_pct.round(1),
        "Wilson 95% CI (ignores clustering)": [f"{lo:.1f} to {hi:.1f}" for lo, hi in zip(A.wilson_lo_pct, A.wilson_hi_pct)],
        "Cluster bootstrap 95% CI": [f"{lo:.1f} to {hi:.1f}" for lo, hi in zip(A.boot_lo_pct, A.boot_hi_pct)],
        "Naive SE, %": A.naive_SE_pct.round(2), "Cluster bootstrap SE, %": A.cluster_SE_pct.round(2),
        "Variance inflation": A.variance_inflation.round(1),
        "Intraclass correlation": A.ICC.round(2), "Mean associations per cluster": A.mean_cluster_size.round(1)})
    b = pd.DataFrame({
        "Task type": Bt.layer.map(LAYER_NAME), "Associations": Bt.n_rows,
        "Naive chi-square, χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.naive_chi2, Bt.naive_p)],
        "GEE, independence, bias-reduced SE (main analysis), Wald χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.gee_ind_wald, Bt.gee_ind_p)],
        "GEE, independence, robust SE, Wald χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.gee_robust_wald, Bt.gee_robust_p)],
        "GEE, exchangeable, Wald χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.gee_exch_wald, Bt.gee_exch_p)],
        "Exchangeable correlation": Bt.gee_exch_rho.round(2),
        "Within-task duplicates removed, GEE Wald χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.dedup_gee_wald, Bt.dedup_gee_p)],
        "Adjusted for task, GEE Wald χ²(3) (P)": [wald(w, p) for w, p in zip(Bt.task_adj_gee_wald, Bt.task_adj_gee_p)]})
    c = pd.DataFrame({
        "Task type": C.layer.map(LAYER_NAME), "Comparison": C.comparison,
        "Rate difference, percentage points (95% CI)": [ci(r, lo, hi) for r, lo, hi in zip(C.rate_diff_pp, C.boot_diff_lo_pp, C.boot_diff_hi_pp)],
        "Naive chi-square, Bonferroni P": C.naive_p_bonf.map(fp),
        "GEE, independence, OR (95% CI)": [orci(*v) for v in zip(C.ind_OR, C.ind_lo, C.ind_hi)],
        "GEE, independence, Bonferroni P (main analysis)": C.ind_p_bonf.map(fp),
        "GEE, independence, robust SE, Bonferroni P": C.robust_p_bonf.map(fp),
        "GEE, exchangeable, OR (95% CI)": [orci(*v) for v in zip(C.exch_OR, C.exch_lo, C.exch_hi)],
        "GEE, exchangeable, Bonferroni P": C.exch_p_bonf.map(fp),
        "Within-task duplicates removed, OR (95% CI)": [orci(*v) for v in zip(C.dedup_OR, C.dedup_lo, C.dedup_hi)],
        "Within-task duplicates removed, Bonferroni P": C.dedup_p_bonf.map(fp),
        "Adjusted for task, OR (95% CI)": [orci(*v) for v in zip(C.task_OR, C.task_lo, C.task_hi)],
        "Adjusted for task, Bonferroni P": C.task_p_bonf.map(fp)})
    return a, b, c


if __name__ == "__main__":
    st.RESULTS.mkdir(exist_ok=True)
    d = st.load()
    A, Bt, C = st.analyse(d)
    A.to_csv(st.RESULTS / "Table3_rates.csv", index=False)
    C.to_csv(st.RESULTS / "Table3_pairwise.csv", index=False)
    s5(d).to_excel(st.RESULTS / "Supplementary_Table_S5.xlsx", index=False)
    a, b, c = s6(A, Bt, C)
    with pd.ExcelWriter(st.RESULTS / "Supplementary_Table_S6.xlsx") as xw:
        a.to_excel(xw, sheet_name="A. Rates", index=False)
        b.to_excel(xw, sheet_name="B. Overall tests", index=False)
        c.to_excel(xw, sheet_name="C. Pairwise", index=False)
    print("Tables written to", st.RESULTS)
