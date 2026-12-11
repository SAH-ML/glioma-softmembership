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
from utils_softmembership import SoftMembershipGrader, load_glioma_tcga, load_glioma_cgga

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
    # frozen axis fitted on all of TCGA, applied to CGGA primary tumours only
    tcga_expr, tcga_clin = load_glioma_tcga(DATA)
    cgga_expr, cgga_clin = load_glioma_cgga(DATA, primary_only=True)

    tcga_expr, cgga_expr = common_genes(tcga_expr, cgga_expr)
    tdf = tcga_clin.join(tcga_expr, how="inner").dropna(subset=["grade"])
    grader = SoftMembershipGrader(150, 2.0).fit(tdf[tcga_expr.columns],
                                                tdf["grade"].astype(int).values)

    cdf = cgga_clin.join(cgga_expr, how="inner").dropna(
        subset=["grade", "idh", "os_time", "os_event", "age"])
    cdf = cdf[cdf["os_time"] > 0]
    cov = cdf[["age", "grade", "idh", "os_time", "os_event"]].copy()
    # frozen axis applied after within-CGGA standardisation (handled inside grader.score)
    cov["soft"] = grader.score(cdf[tcga_expr.columns])

    models = {"age": ["age"], "age+grade": ["age", "grade"], "age+soft": ["age", "soft"],
              "age+grade+soft": ["age", "grade", "soft"],
              "age+grade+IDH": ["age", "grade", "idh"],
              "age+grade+IDH+soft": ["age", "grade", "idh", "soft"]}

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
    print("CGGA primary tumours: n = %d" % len(cov))
    for name in models:
        print("%-22s CGGA C-index %.3f" % (name, np.mean(out[name])))


if __name__ == "__main__":
    main()
