"""
Core soft-membership grading utilities.

A continuous grade score is built from an ordered set of class prototypes using
the fuzzy c-means membership rule. Every outcome-aware step (gene standardisation,
feature selection, prototype estimation) is fitted on training data only, so the
grader can be dropped into a cross-validation loop without leakage.

Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata


def spearman_abs(x, y):
    """Absolute Spearman correlation between a 1D array x and ordinal labels y."""
    rx = rankdata(x)
    ry = rankdata(y)
    rx = rx - rx.mean()
    ry = ry - ry.mean()
    denom = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    if denom == 0:
        return 0.0
    return abs((rx * ry).sum() / denom)


class SoftMembershipGrader:
    """
    Fit an ordered-prototype soft-membership grader on training data only.

    Parameters
    ----------
    n_genes : int
        Number of genes retained by absolute Spearman correlation with the label.
    m : float
        Fuzzy c-means fuzzifier (m = 2 is the standard choice).
    """

    def __init__(self, n_genes=150, m=2.0):
        self.n_genes = n_genes
        self.m = m
        self.genes_ = None
        self.mu_ = None          # per-gene training mean
        self.sd_ = None          # per-gene training sd
        self.levels_ = None      # ordered grade levels
        self.prototypes_ = None  # one standardised prototype per level

    def _standardise_fit(self, X):
        self.mu_ = X.mean(axis=0)
        self.sd_ = X.std(axis=0).replace(0, 1.0)

    def _standardise_apply(self, X):
        return (X[self.genes_] - self.mu_[self.genes_]) / self.sd_[self.genes_]

    def fit(self, X, y):
        """X: samples x genes DataFrame. y: ordinal grade label (array-like)."""
        X = pd.DataFrame(X)
        y = np.asarray(y)
        # 1. standardise per gene on training samples only
        self._standardise_fit(X)
        Xz_all = (X - self.mu_) / self.sd_
        # 2. select top genes by absolute Spearman with the ordinal label
        scores = {g: spearman_abs(Xz_all[g].values, y) for g in Xz_all.columns}
        self.genes_ = [g for g, _ in sorted(scores.items(), key=lambda kv: kv[1],
                                            reverse=True)[:self.n_genes]]
        Xz = Xz_all[self.genes_]
        # 3. ordered class prototypes = training mean profile per grade level
        self.levels_ = np.array(sorted(np.unique(y)))
        self.prototypes_ = np.vstack([Xz.values[y == lv].mean(axis=0)
                                      for lv in self.levels_])
        return self

    def memberships(self, X):
        """Return the fuzzy membership matrix (samples x levels)."""
        Xz = self._standardise_apply(pd.DataFrame(X)).values
        # squared Euclidean distance to each prototype
        d2 = np.stack([((Xz - p) ** 2).sum(axis=1) for p in self.prototypes_], axis=1)
        d2 = np.clip(d2, 1e-12, None)
        power = 1.0 / (self.m - 1.0)
        inv = d2 ** (-power)
        U = inv / inv.sum(axis=1, keepdims=True)
        return U

    def score(self, X):
        """Continuous soft grade score = expected grade level under the membership."""
        U = self.memberships(X)
        return U @ self.levels_

    def entropy(self, X):
        """Membership entropy: how mixed the assignment is (0 = crisp)."""
        U = np.clip(self.memberships(X), 1e-12, None)
        return -(U * np.log(U)).sum(axis=1)


# ---------------------------------------------------------------------------
# Clinical-data harmonisation
# ---------------------------------------------------------------------------
# The raw pulls are in native cBioPortal / CGGA format. These loaders map them
# to the common schema the analysis scripts use: grade (2/3/4), idh (0/1), age,
# os_time, os_event, plus a log2 expression matrix (samples x genes). Every
# script loads data through these so the harmonisation is defined in one place.

def load_glioma_tcga(data_dir):
    """TCGA diffuse glioma. grade: G2->2, G3->3, glioblastoma->4; IDH from the
    mutation table (IDH1 or IDH2 mutant). Returns (expr_log2, clinical)."""
    clin = pd.read_csv(data_dir + "glioma_clinical.csv", index_col=0)
    mut = pd.read_csv(data_dir + "glioma_mutations.csv").set_index("sample")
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
    raw = pd.read_csv(data_dir + "glioma_rsem_csv.gz", index_col=0)
    expr = np.log2(raw.groupby("symbol").mean().T.clip(lower=0) + 1.0)
    return expr, clin


def load_glioma_cgga(data_dir, primary_only=True):
    """CGGA mRNAseq_693. grade: WHO II/III/IV -> 2/3/4; idh from
    IDH_mutation_status; os_time in days; os_event from the Censor column.
    primary_only restricts to primary (not recurrent) tumours, which is the
    cohort used for external survival validation. Returns (expr_log2, clinical)."""
    cc = pd.read_csv(data_dir + "cgga693_clinical.csv").set_index("CGGA_ID")
    cc["grade"] = cc["Grade"].map({"WHO II": 2, "WHO III": 3, "WHO IV": 4})
    cc["idh"] = cc["IDH_mutation_status"].map({"Mutant": 1, "Wildtype": 0})
    cc["age"] = pd.to_numeric(cc["Age"], errors="coerce")
    cc["os_time"] = pd.to_numeric(cc["OS"], errors="coerce")
    cens = [c for c in cc.columns if c.startswith("Censor")][0]
    cc["os_event"] = pd.to_numeric(cc[cens], errors="coerce")
    if primary_only:
        cc = cc[cc["PRS_type"].astype(str).str.strip().str.lower() == "primary"]
    cg = pd.read_csv(data_dir + "cgga693_expression.csv.gz", index_col=0)
    expr = np.log2(cg.T.clip(lower=0) + 1.0)
    return expr, cc
