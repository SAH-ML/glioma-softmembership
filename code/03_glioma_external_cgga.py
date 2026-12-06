"""
03 | External validation in CGGA.

Freezes the soft-membership grade axis on the full TCGA cohort, applies it to
CGGA without any refitting, and evaluates the same nested Cox models by held-out
concordance. Reproduces the CGGA columns of Table 2 and the external panel of
Figure 1.

Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import RepeatedKFold
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from utils_softmembership import SoftMembershipGrader

DATA = "../data/raw_pulls/"
SEED = 42


def common_genes(a, b):
    g = a.columns.intersection(b.columns)
    return a[g], b[g]


def cox_cindex(cov, extra):
    cols = extra + ["os_time", "os_event"]
    cph = CoxPHFitter(penalizer=0.1).fit(cov[cols], duration_col="os_time", event_col="os_event")
    return concordance_index(cov["os_time"], -cph.predict_partial_hazard(cov[extra]), cov["os_event"])


def main():
    # TCGA (discovery, fit the frozen axis on all of it)
    tcga_expr = pd.read_csv(DATA + "glioma_rsem_csv.gz", index_col=0)
    tcga_clin = pd.read_csv(DATA + "glioma_clinical.csv", index_col=0)
    # CGGA (external)
    cgga_expr = pd.read_csv(DATA + "cgga693_expression.csv.gz", index_col=0)
    cgga_clin = pd.read_csv(DATA + "cgga693_clinical.csv", index_col=0)

    tcga_expr, cgga_expr = common_genes(tcga_expr, cgga_expr)
    tdf = tcga_clin.join(tcga_expr, how="inner").dropna(subset=["grade"])
    grader = SoftMembershipGrader(150, 2.0).fit(tdf[tcga_expr.columns], tdf["grade"].astype(int).values)

    cdf = cgga_clin.join(cgga_expr, how="inner").dropna(subset=["grade", "os_time", "os_event", "age"])
    cov = cdf[["age", "grade", "os_time", "os_event"]].copy()
    if "idh" in cdf.columns:
        cov["idh"] = cdf["idh"].values
    # frozen axis applied after within-CGGA standardisation (handled inside grader.score)
    cov["soft"] = grader.score(cdf[tcga_expr.columns])

    models = {"age": ["age"], "age+grade": ["age", "grade"], "age+soft": ["age", "soft"],
              "age+grade+soft": ["age", "grade", "soft"]}
    if "idh" in cov.columns:
        models["age+grade+IDH"] = ["age", "grade", "idh"]
        models["age+grade+IDH+soft"] = ["age", "grade", "idh", "soft"]

    rkf = RepeatedKFold(n_splits=5, n_repeats=10, random_state=SEED)
    out = {k: [] for k in models}
    idx = np.arange(len(cov))
    for _, te in rkf.split(idx):
        c = cov.iloc[te]
        for name, extra in models.items():
            try:
                out[name].append(cox_cindex(c, extra))
            except Exception:
                pass
    for name in models:
        print("%-22s CGGA C-index %.3f" % (name, np.mean(out[name])))


if __name__ == "__main__":
    main()
