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
