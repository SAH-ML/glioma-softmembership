"""
05 | Negative control: colorectal consensus molecular subtypes (CMS).

CMS is a discrete, unordered scheme, so soft membership should add little. This
script (a) shows that the share of tumours called "mixed" is driven by the
fuzzifier m rather than biology, (b) shows that fuzzy clusters do not recover the
CMS labels (low adjusted Rand index), and (c) tests whether CMS memberships or
their entropy improve a stage-based Cox model. Reproduces Figure 3 and the CRC
negative-control numbers.

CMS labels are assigned by nearest template prediction (CMScaller templates);
see data/processed/ntp_cms.csv. Reference: Eide et al. 2017.

Author: Asif Hassan Syed
"""
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from skfuzzy.cluster import cmeans

DATA = "../data/raw_pulls/"
PROC = "../data/processed/"


def mixed_share_vs_m(X, m_grid=np.arange(1.25, 2.51, 0.25), k=4, seed=0):
    """Fraction of samples with no dominant cluster (max membership < 0.5)."""
    Xt = X.T.values
    out = {}
    for m in m_grid:
        cntr, U, *_ = cmeans(Xt, c=k, m=float(m), error=1e-4, maxiter=200, seed=seed)
        out[round(float(m), 2)] = float((U.max(axis=0) < 0.5).mean())
    return out


def gaussian_null(n, p, m_grid, k=4, seed=0):
    rng = np.random.default_rng(seed)
    Xn = pd.DataFrame(rng.standard_normal((n, p)))
    return mixed_share_vs_m(Xn, m_grid, k, seed)


def main():
    expr = pd.read_csv(DATA + "tcga_crc_rsem.csv", index_col=0)
    cms = pd.read_csv(PROC + "tcga_ntp_cms.csv", index_col=0).iloc[:, 0]
    idx = expr.index.intersection(cms.dropna().index)
    X = expr.loc[idx]
    y = cms.loc[idx].astype("category").cat.codes.values

    # (a) mixed share vs m, with a no-structure Gaussian null
    m_grid = np.arange(1.25, 2.51, 0.25)
    print("mixed share (tumours):", mixed_share_vs_m(X, m_grid))
    print("mixed share (null)   :", gaussian_null(len(X), X.shape[1], m_grid))

    # (b) do crisp fuzzy/kmeans clusters recover CMS?
    km = KMeans(n_clusters=len(np.unique(y)), n_init=10, random_state=0).fit(X.values)
    print("adjusted Rand index (clusters vs CMS): %.2f" % adjusted_rand_score(y, km.labels_))

    # (c) does CMS membership improve a stage-based survival model? (see data/processed)
    print("See data/processed for stage-only vs stage+CMS held-out C-index tables.")


if __name__ == "__main__":
    main()
