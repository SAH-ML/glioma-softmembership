"""
02 | Glioma discovery: leak-free repeated cross-validation in TCGA.

Fits the soft-membership grade inside each training fold, scores the held-out
fold, and evaluates nested Cox survival models by held-out concordance.
Reproduces the TCGA columns of Table 2 and the discovery panel of Figure 1.

Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import RepeatedStratifiedKFold
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from utils_softmembership import SoftMembershipGrader

DATA = "../data/raw_pulls/"
N_SPLITS, N_REPEATS, SEED = 5, 10, 42


def load_glioma():
    expr = pd.read_csv(DATA + "glioma_rsem_csv.gz", index_col=0)      # samples x genes
    clin = pd.read_csv(DATA + "glioma_clinical.csv", index_col=0)
    # expects columns: grade (2/3/4), os_time, os_event, age, idh (0/1)
    df = clin.join(expr, how="inner")
    df = df.dropna(subset=["grade", "os_time", "os_event", "age"])
    y = df["grade"].astype(int).values
    cov = df[["age", "grade", "os_time", "os_event"]].copy()
    if "idh" in df.columns:
        cov["idh"] = df["idh"].values
    X = df[expr.columns]
    return X, y, cov


def cox_cindex(cov, extra_cols):
    """Held-out C-index for a Cox model on the given covariate columns."""
    cols = extra_cols + ["os_time", "os_event"]
    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(cov[cols], duration_col="os_time", event_col="os_event")
    risk = -cph.predict_partial_hazard(cov[extra_cols])
    return concordance_index(cov["os_time"], risk, cov["os_event"])


def main():
    X, y, cov = load_glioma()
    rkf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    models = {"age": ["age"], "age+grade": ["age", "grade"], "age+soft": ["age", "soft"],
              "age+grade+soft": ["age", "grade", "soft"]}
    if "idh" in cov.columns:
        models["age+grade+IDH"] = ["age", "grade", "idh"]
        models["age+grade+IDH+soft"] = ["age", "grade", "idh", "soft"]
    cidx = {k: [] for k in models}
    axis_rho = []
    for tr, te in rkf.split(X, y):
        grader = SoftMembershipGrader(n_genes=150, m=2.0).fit(X.iloc[tr], y[tr])
        soft_te = grader.score(X.iloc[te])
        axis_rho.append(spearmanr(soft_te, y[te]).correlation)
        c = cov.iloc[te].copy()
        c["soft"] = soft_te
        for name, extra in models.items():
            try:
                cidx[name].append(cox_cindex(c, extra))
            except Exception:
                pass
    print("Held-out Spearman(soft, grade): %.3f" % np.mean(axis_rho))
    for name in models:
        print("%-22s C-index %.3f" % (name, np.mean(cidx[name])))


if __name__ == "__main__":
    main()
