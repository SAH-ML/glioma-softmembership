"""
04 | Cross-platform transfer of the frozen glioma grade axis.

Applies the TCGA-fitted axis to two microarray cohorts (GSE16011 and REMBRANDT /
GSE108474) without refitting, and reports the Spearman correlation between the
transferred score and recorded grade. A within-REMBRANDT refit distinguishes a
true absence of signal from a technical, platform-level transfer failure.
Reproduces Figure 2.

Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import StratifiedKFold
from utils_softmembership import SoftMembershipGrader

DATA = "../data/raw_pulls/"


def load_array_cohort(name):
    """Return (expr samples x genes, grade series). GEO matrices are fetched by
    scripts_data_pull/fetch_geo_cohorts.py; see data/DATA_SOURCES.md."""
    expr = pd.read_csv(f"{DATA}{name}_expression.csv.gz", index_col=0)
    grade = pd.read_csv(f"{DATA}{name}_grade.csv", index_col=0).iloc[:, 0]
    return expr, grade


def within_cohort_cv(expr, grade, seed=42):
    y = grade.dropna().astype(int)
    X = expr.loc[y.index]
    skf = StratifiedKFold(5, shuffle=True, random_state=seed)
    rhos = []
    for tr, te in skf.split(X, y):
        g = SoftMembershipGrader(150, 2.0).fit(X.iloc[tr], y.values[tr])
        rhos.append(spearmanr(g.score(X.iloc[te]), y.values[te]).correlation)
    return float(np.mean(rhos))


def main():
    tcga_expr = pd.read_csv(DATA + "glioma_rsem_csv.gz", index_col=0)
    tcga_clin = pd.read_csv(DATA + "glioma_clinical.csv", index_col=0)
    tdf = tcga_clin.join(tcga_expr, how="inner").dropna(subset=["grade"])

    for name in ["GSE16011", "GSE108474"]:
        expr, grade = load_array_cohort(name)
        genes = tcga_expr.columns.intersection(expr.columns)
        grader = SoftMembershipGrader(150, 2.0).fit(tdf[genes], tdf["grade"].astype(int).values)
        score = pd.Series(grader.score(expr[genes]), index=expr.index)
        y = grade.dropna().astype(int)
        idx = score.index.intersection(y.index)
        rho = spearmanr(score.loc[idx], y.loc[idx]).correlation
        print(f"{name}: transfer Spearman rho = {rho:+.3f} (n={len(idx)})")
        if abs(rho) < 0.2:
            cv = within_cohort_cv(expr, grade)
            print(f"  within-{name} refit CV rho = {cv:+.3f} (signal present => technical transfer failure)")


if __name__ == "__main__":
    main()
