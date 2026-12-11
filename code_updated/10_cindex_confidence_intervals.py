"""
10 | Bootstrap confidence intervals and paired increment tests for the
nested-Cox concordance indices (Table 4, Supplementary Table S1, Figure 2).

For each nested survival model we fit a Cox model on the full cohort using the
out-of-fold soft-membership score (so the score itself is leak-free), then
resample patients with replacement (2000 draws) to obtain a 95% bootstrap
confidence interval for each model's held-out C-index. The increment
attributable to the score is estimated with a PAIRED bootstrap: the same
resampled patients are evaluated under both nested models on each draw, giving
a confidence interval and a two-sided bootstrap p-value for the added value.

TCGA uses the saved out-of-fold scores (glioma_oof_scores.csv). CGGA uses the
frozen TCGA grade axis applied to the CGGA mRNAseq_693 cohort, restricted to
primary tumours (the cohort used throughout the external validation).

Writes: data/processed/cindex_CIs_final.json

Author: Asif Hassan Syed
"""
import json
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from utils_softmembership import SoftMembershipGrader

PROC = "../data/processed/"
RAW = "../data/raw_pulls/"
RNG = np.random.default_rng(2024)
N_BOOT = 2000

MODELS = {
    "age": ["age"],
    "age_grade": ["age", "grade"],
    "age_soft": ["age", "soft_z"],
    "age_grade_soft": ["age", "grade", "soft_z"],
    "age_grade_idh": ["age", "grade", "idh"],
    "age_grade_idh_soft": ["age", "grade", "idh", "soft_z"],
}
INCREMENTS = {
    "soft_vs_grade": ("age_grade", "age_grade_soft"),
    "soft_vs_gradeIDH": ("age_grade_idh", "age_grade_idh_soft"),
}


def _risk(df, cols):
    cph = CoxPHFitter(penalizer=0.1).fit(
        df[cols + ["os_time", "os_event"]], "os_time", "os_event")
    return -cph.predict_partial_hazard(df[cols]).values


def analyse(df):
    t, e = df["os_time"].values, df["os_event"].values
    risk = {m: _risk(df, c) for m, c in MODELS.items()}
    point = {m: concordance_index(t, risk[m], e) for m in MODELS}
    n = len(df)
    boot = {m: [] for m in MODELS}
    incr = {k: [] for k in INCREMENTS}
    for _ in range(N_BOOT):
        ix = RNG.integers(0, n, n)
        ti, ei = t[ix], e[ix]
        cc = {}
        for m in MODELS:
            try:
                cc[m] = concordance_index(ti, risk[m][ix], ei)
            except Exception:
                cc[m] = np.nan
            boot[m].append(cc[m])
        for k, (b, f) in INCREMENTS.items():
            incr[k].append(cc[f] - cc[b])
    out = {"n": int(n), "models": {}, "increments": {}}
    for m in MODELS:
        a = np.array(boot[m]); a = a[~np.isnan(a)]
        out["models"][m] = dict(
            c=round(point[m], 3),
            lo=round(float(np.percentile(a, 2.5)), 3),
            hi=round(float(np.percentile(a, 97.5)), 3))
    for k in INCREMENTS:
        a = np.array(incr[k])
        out["increments"][k] = dict(
            dC=round(float(np.mean(a)), 4),
            lo=round(float(np.percentile(a, 2.5)), 4),
            hi=round(float(np.percentile(a, 97.5)), 4),
            p=float(max(1, 2 * min((a <= 0).sum(), (a >= 0).sum())) / len(a)))
    return out


def tcga_frame():
    d = pd.read_csv(PROC + "glioma_oof_scores.csv", index_col=0)
    d = d.dropna(subset=["idh", "grade", "age", "os_time", "os_event", "soft"]).copy()
    d["soft_z"] = (d["soft"] - d["soft"].mean()) / d["soft"].std()
    return d


def cgga_frame():
    # frozen TCGA axis -> score CGGA; restrict to primary tumours
    raw = pd.read_csv(RAW + "glioma_rsem_csv.gz", index_col=0)
    texpr = np.log2(raw.groupby("symbol").mean().T.clip(lower=0) + 1.0)
    tclin = pd.read_csv(RAW + "glioma_clinical.csv", index_col=0)
    tg = pd.Series(np.nan, index=tclin.index)
    tg[tclin["GRADE"] == "G2"] = 2
    tg[tclin["GRADE"] == "G3"] = 3
    tg[tclin["CANCER_TYPE_DETAILED"] == "Glioblastoma Multiforme"] = 4
    ty = tg.dropna().astype(int)
    cg = pd.read_csv(RAW + "cgga693_expression.csv.gz", index_col=0)
    cexpr = np.log2(cg.T.clip(lower=0) + 1.0)
    common = [g for g in texpr.columns if g in set(cexpr.columns)]
    grader = SoftMembershipGrader(150, 2.0).fit(texpr.loc[ty.index, common], ty.values)
    soft = pd.Series(grader.score(cexpr[common]), index=cexpr.index, name="soft")

    cc = pd.read_csv(RAW + "cgga693_clinical.csv").set_index("CGGA_ID")
    cc["grade"] = cc["Grade"].map({"WHO II": 2, "WHO III": 3, "WHO IV": 4})
    cc["idh"] = cc["IDH_mutation_status"].map({"Mutant": 1, "Wildtype": 0})
    cc["age"] = pd.to_numeric(cc["Age"], errors="coerce")
    cc["os_time"] = pd.to_numeric(cc["OS"], errors="coerce")
    cens = [c for c in cc.columns if c.startswith("Censor")][0]
    cc["os_event"] = pd.to_numeric(cc[cens], errors="coerce")
    cc["soft"] = soft.reindex(cc.index)
    dc = cc[cc["PRS_type"].astype(str).str.strip().str.lower().eq("primary")]
    dc = dc.dropna(subset=["grade", "idh", "age", "os_time", "os_event", "soft"]).copy()
    dc = dc[dc["os_time"] > 0]
    dc["soft_z"] = (dc["soft"] - dc["soft"].mean()) / dc["soft"].std()
    return dc


if __name__ == "__main__":
    res = {"TCGA": analyse(tcga_frame()), "CGGA_primary": analyse(cgga_frame())}
    with open(PROC + "cindex_CIs_final.json", "w") as f:
        json.dump(res, f, indent=2)
    for name, r in res.items():
        print(f"==== {name} n={r['n']} ====")
        for m, v in r["models"].items():
            print(f"  {m:<20s} {v['c']:.3f} [{v['lo']:.3f}, {v['hi']:.3f}]")
        for k, v in r["increments"].items():
            print(f"  INC {k:<16s} dC={v['dC']:+.4f} [{v['lo']:+.4f}, {v['hi']:+.4f}] p={v['p']:.3g}")
    print("wrote cindex_CIs_final.json")
