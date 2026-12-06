"""
06 | Axis recovery control: monoclonal gammopathy to myeloma progression.

The MGUS -> smouldering -> multiple myeloma series is a genuinely ordered axis,
but no molecular endpoint independent of the expression profile exists for it, so
this is a consistency and transfer check, not an independent validation. The
script recovers the ordered axis within GSE47552 by cross-validation and tests
transfer of the frozen axis to GSE6477 and GSE5900. Reproduces Figure 4.

Stage order: Normal(0) < MGUS(1) < SMM(2) < MM(3).
Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import StratifiedKFold
from utils_softmembership import SoftMembershipGrader

DATA = "../data/raw_pulls/"
STAGE = {"Normal": 0, "MGUS": 1, "SMM": 2, "MM": 3}


def load(name):
    """expr samples x genes, stage series mapped to 0..3; see DATA_SOURCES.md."""
    expr = pd.read_csv(f"{DATA}{name}_expression.csv.gz", index_col=0)
    stage = pd.read_csv(f"{DATA}{name}_stage.csv", index_col=0).iloc[:, 0].map(STAGE)
    return expr, stage.dropna().astype(int)


def within_cohort_cv(expr, stage, seed=42):
    X = expr.loc[stage.index]
    skf = StratifiedKFold(5, shuffle=True, random_state=seed)
    rhos = []
    for tr, te in skf.split(X, stage.values):
        g = SoftMembershipGrader(150, 2.0).fit(X.iloc[tr], stage.values[tr])
        rhos.append(spearmanr(g.score(X.iloc[te]), stage.values[te]).correlation)
    return float(np.mean(rhos)), rhos


def main():
    # discovery cohort
    expr0, stage0 = load("GSE47552")
    cv_mean, _ = within_cohort_cv(expr0, stage0)
    g = SoftMembershipGrader(150, 2.0).fit(expr0.loc[stage0.index], stage0.values)
    full = spearmanr(g.score(expr0.loc[stage0.index]), stage0.values).correlation
    print("GSE47552 discovery: full-fit rho %.2f, cross-validated rho %.2f" % (full, cv_mean))

    # transfer with the frozen GSE47552 axis
    for name in ["GSE6477", "GSE5900"]:
        expr, stage = load(name)
        genes = expr0.columns.intersection(expr.columns)
        gt = SoftMembershipGrader(150, 2.0).fit(expr0.loc[stage0.index, genes], stage0.values)
        score = pd.Series(gt.score(expr[genes]), index=expr.index)
        idx = score.index.intersection(stage.index)
        rho = spearmanr(score.loc[idx], stage.loc[idx]).correlation
        print("%s transfer: rho %.2f (n=%d)" % (name, rho, len(idx)))


if __name__ == "__main__":
    main()
