"""
09 | Clinical utility of the soft-membership grade: within-grade/IDH
     restratification, decision-curve and net-reclassification analysis, and a
     cross-platform batch-correction test on REMBRANDT.

Reproduces Figure 3 (Figure6_clinical_utility) and Supplementary Table S4, and
the REMBRANDT batch-correction numbers in Section 4.5.

Every outcome-aware step remains leak-free: survival restratification uses the
out-of-fold soft score (each patient scored only when held out), produced by the
repeated cross-validation of script 02.

Author: Asif Hassan Syed
"""
import numpy as np, pandas as pd, sys
from scipy.stats import spearmanr, rankdata
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from utils_softmembership import SoftMembershipGrader

DATA = "../data/raw_pulls/"
T_HORIZON = 24.0  # months (2-year decision-curve horizon)


def load_tcga():
    """Harmonise the TCGA diffuse-glioma cohort from raw cBioPortal fields.
       grade: G2->2, G3->3, glioblastoma->4 ; IDH from the mutation table."""
    clin = pd.read_csv(DATA + "glioma_clinical.csv", index_col=0)
    mut = pd.read_csv(DATA + "glioma_mutations.csv").set_index("sample")
    g = pd.Series(np.nan, index=clin.index)
    g[clin["GRADE"] == "G2"] = 2
    g[clin["GRADE"] == "G3"] = 3
    g[clin["CANCER_TYPE_DETAILED"] == "Glioblastoma Multiforme"] = 4
    clin["grade"] = g
    clin["age"] = pd.to_numeric(clin["AGE"], errors="coerce")
    clin["os_time"] = pd.to_numeric(clin["OS_MONTHS"], errors="coerce")
    clin["os_event"] = np.where(clin["OS_STATUS"].astype(str).str.startswith("1"), 1.0,
                        np.where(clin["OS_STATUS"].astype(str).str.startswith("0"), 0.0, np.nan))
    idh = ((mut["IDH1_status"] == "M") | (mut["IDH2_status"] == "M")).astype(int)
    clin["idh"] = clin.index.map(idh).astype(float)
    raw = pd.read_csv(DATA + "glioma_rsem_csv.gz", index_col=0)
    expr = np.log2(raw.groupby("symbol").mean().T.clip(lower=0) + 1.0)
    df = clin.join(expr, how="inner").dropna(subset=["grade", "os_time", "os_event", "age", "idh"])
    return df, list(expr.columns)


def out_of_fold_scores(df, genes, n_splits=5, n_repeats=10, seed=42):
    y = df["grade"].astype(int).values
    X = df[genes]
    oof = np.zeros(len(df)); cnt = np.zeros(len(df))
    rkf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    for tr, te in rkf.split(X, y):
        gr = SoftMembershipGrader(150, 2.0).fit(X.iloc[tr], y[tr])
        oof[te] += gr.score(X.iloc[te]); cnt[te] += 1
    return oof / cnt


def restratify(df):
    """Within-subgroup log-rank (median split) and Cox HR per whole-cohort SD."""
    df = df.copy(); df["soft_z"] = (df["soft"] - df["soft"].mean()) / df["soft"].std()
    out = []
    groups = {"Histological grade 2": df["grade"] == 2, "Histological grade 3": df["grade"] == 3,
              "Glioblastoma (grade 4)": df["grade"] == 4, "IDH-wildtype": df["idh"] == 0,
              "IDH-mutant": df["idh"] == 1}
    for name, mask in groups.items():
        s = df[mask]
        med = s["soft"].median(); hi = s[s["soft"] > med]; lo = s[s["soft"] <= med]
        lr = logrank_test(hi["os_time"], lo["os_time"], hi["os_event"], lo["os_event"]).p_value
        cph = CoxPHFitter().fit(s[["soft_z", "os_time", "os_event"]], "os_time", "os_event")
        hr = np.exp(cph.params_["soft_z"]); ci = np.exp(cph.confidence_intervals_.loc["soft_z"].values)
        out.append((name, len(s), int(s["os_event"].sum()), lr, hr, ci[0], ci[1]))
        print(f"  {name:22s} n={len(s):3d} ev={int(s['os_event'].sum()):3d} "
              f"logrank p={lr:.1e}  HR/SD={hr:.2f} ({ci[0]:.2f}-{ci[1]:.2f})")
    return out


def decision_curve(df, t=T_HORIZON):
    base = CoxPHFitter(penalizer=0.01).fit(df[["age", "grade", "idh", "os_time", "os_event"]], "os_time", "os_event")
    df = df.copy(); df["soft_z"] = (df["soft"] - df["soft"].mean()) / df["soft"].std()
    full = CoxPHFitter(penalizer=0.01).fit(df[["age", "grade", "idh", "soft_z", "os_time", "os_event"]], "os_time", "os_event")
    df["r_base"] = 1 - base.predict_survival_function(df, times=[t]).T.values.ravel()
    df["r_full"] = 1 - full.predict_survival_function(df, times=[t]).T.values.ravel()
    def km_rate(d): return 0.0 if len(d) == 0 else float(1 - KaplanMeierFitter().fit(d["os_time"], d["os_event"]).predict(t))
    def nb(col, pt):
        fl = df[df[col] >= pt]; n = len(df)
        if len(fl) == 0: return 0.0
        ev = km_rate(fl); fr = len(fl) / n
        return ev * fr - (1 - ev) * fr * (pt / (1 - pt))
    for pt in [0.15, 0.20, 0.25, 0.30]:
        print(f"  threshold {pt:.2f}: net benefit base={nb('r_base', pt):.3f}  +soft={nb('r_full', pt):.3f}")


def rembrandt_batch_test(df, genes):
    """Frozen-axis transfer to REMBRANDT (GSE108474), quantile-normalised to the
       TCGA reference, versus a within-cohort refit. Needs the GEO series matrix
       fetched by scripts_data_pull/fetch_geo_cohorts.py into geo_raw/."""
    import gzip, os
    from io import StringIO
    path = "geo_raw/GSE108474_series_matrix.txt.gz"
    if not os.path.exists(path):
        print("  (REMBRANDT matrix not present; run scripts_data_pull/fetch_geo_cohorts.py)"); return
    grader = SoftMembershipGrader(150, 2.0).fit(df[genes], df["grade"].astype(int).values)
    with gzip.open(path, "rt", errors="ignore") as fh:
        lines = fh.readlines()
    b = [i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
    e = [i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end")][0]
    tbl = pd.read_csv(StringIO("".join(lines[b + 1:e])), sep="\t", index_col=0)
    tbl.index = tbl.index.str.strip('"'); tbl.columns = [c.strip('"') for c in tbl.columns]
    gpl = pd.read_csv("../data/processed/GPL570_map.csv").set_index("probe")["symbol"].dropna()
    rexpr = tbl.join(gpl.rename("symbol"), how="inner").groupby("symbol").mean().T
    rexpr = rexpr.apply(lambda c: c.fillna(c.mean()), axis=0)
    # grade from the series characteristics is parsed upstream; reuse processed transfer grades
    grade = pd.read_pickle("../data/processed/glioma_transfer.pkl")["res"]["GSE108474"][1]
    y = pd.to_numeric(grade, errors="coerce").dropna()
    shared = [x for x in grader.genes_ if x in rexpr.columns]
    idx_g = [grader.genes_.index(x) for x in shared]
    protos = grader.prototypes_[:, idx_g]; levels = grader.levels_
    def score(Z):
        d2 = np.clip(np.stack([((Z - p) ** 2).sum(1) for p in protos], axis=1), 1e-12, None)
        inv = d2 ** (-1.0); return (inv / inv.sum(1, keepdims=True)) @ levels
    R = rexpr[shared]
    tref = df[shared]
    Rq = R.copy()
    for g in shared:
        ref = np.sort(tref[g].values); rk = (rankdata(R[g].values) - 1) / (len(R) - 1)
        Rq[g] = np.interp(rk, np.linspace(0, 1, len(ref)), ref)
    sq = pd.Series(score(((Rq - grader.mu_[shared]) / grader.sd_[shared].replace(0, 1.0)).values), index=R.index)
    i = sq.index.intersection(y.index)
    print(f"  quantile-normalised frozen transfer: rho={spearmanr(sq.loc[i], y.loc[i]).correlation:+.3f}")
    # within-cohort refit
    yy = y.astype(int); Xf = rexpr.loc[yy.index]
    rhos = [spearmanr(SoftMembershipGrader(150, 2.0).fit(Xf.iloc[tr], yy.values[tr]).score(Xf.iloc[te]), yy.values[te]).correlation
            for tr, te in StratifiedKFold(5, shuffle=True, random_state=42).split(Xf, yy)]
    print(f"  within-REMBRANDT refit CV: rho={np.mean(rhos):+.3f}")


def main():
    df, genes = load_tcga()
    print(f"TCGA n={len(df)}  grade {df['grade'].astype(int).value_counts().sort_index().to_dict()}")
    df["soft"] = out_of_fold_scores(df, genes)
    print("Held-out Spearman(soft, grade): %.3f" % spearmanr(df["soft"], df["grade"]).correlation)
    print("\nWithin-subgroup restratification (Table S4):")
    restratify(df)
    print("\nDecision curve (2-year):")
    decision_curve(df)
    print("\nREMBRANDT cross-platform batch-correction test:")
    rembrandt_batch_test(df, genes)


if __name__ == "__main__":
    main()
