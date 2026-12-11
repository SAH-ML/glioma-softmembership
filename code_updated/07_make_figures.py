"""
07 | Build the four main figures from the saved result objects.

Reads the pickles written by scripts 02-06 (data/processed/) and writes the
publication figures to figures/ as 600 dpi TIFF. Negative values are rendered
with a true minus sign. Figure 1 in the manuscript is the framework schematic
(drawn separately); Figure 4 (colorectal control) is produced by script 05.
This script writes Figure 2 (glioma survival), Figure 3 (transfer) and Figure 5
(myeloma axis).

Author: Asif Hassan Syed
"""
import pickle
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

PROC = "../data/processed/"
FIG = "../figures/"
MINUS = "−"


def fmt(v, nd=2):
    s = f"{abs(v):.{nd}f}"
    return (MINUS + s) if v < 0 else s


def load(n):
    with open(PROC + n, "rb") as f:
        return pickle.load(f)


def fig1_survival():
    """Figure 2: nested-Cox held-out C-index with 95% bootstrap CIs, from
    10_cindex_confidence_intervals.py (data/processed/cindex_CIs_final.json)."""
    import json
    res = json.load(open(PROC + "cindex_CIs_final.json"))
    order = ["age", "age_grade", "age_soft", "age_grade_soft",
             "age_grade_idh", "age_grade_idh_soft"]
    labels = ["Age", "Age + grade", "Age + score", "Age + grade + score",
              "Age + grade + IDH", "Age + grade + IDH + score"]
    panels = [("TCGA (discovery)", res["TCGA"]),
              ("CGGA (external, primary)", res["CGGA_primary"])]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
    for ax, (title, r) in zip(axes, panels):
        pts = [r["models"][m]["c"] for m in order]
        lo = [r["models"][m]["c"] - r["models"][m]["lo"] for m in order]
        hi = [r["models"][m]["hi"] - r["models"][m]["c"] for m in order]
        y = np.arange(len(order))
        cols = ["#4C78A8" if "soft" in m else "#9AA6B2" for m in order]
        ax.errorbar(pts, y, xerr=[lo, hi], fmt="none", ecolor="#B0B7C0",
                    elinewidth=1.2, capsize=3, zorder=1)
        ax.scatter(pts, y, s=34, c=cols, zorder=3, edgecolor="white", linewidth=0.6)
        for yi, m in enumerate(order):
            ax.text(r["models"][m]["hi"] + 0.006, yi, "%.3f" % r["models"][m]["c"],
                    va="center", fontsize=7.5, color="#333333")
        ax.set_yticks(y)
        ax.set_yticklabels(labels)
        ax.invert_yaxis()
        ax.set_xlabel("Held-out C-index (overall survival)")
        ax.set_title(title, loc="left", fontsize=9)
        ax.set_xlim(0.58, 0.92)
        ax.grid(axis="x", ls=":", alpha=0.4)
    fig.tight_layout()
    fig.savefig(FIG + "Figure2_glioma_survival.tiff", dpi=600, format="tiff",
                bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def fig2_transfer():
    t = load("glioma_transfer.pkl")["res"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3))
    for ax, key, disp in [(axes[0], "GSE16011", "GSE16011"), (axes[1], "GSE108474", "GSE108474")]:
        score, grade = t[key]
        s = pd.Series(score)
        gg = pd.to_numeric(pd.Series(grade), errors="coerce")
        idx = s.index.intersection(gg.dropna().index)
        s, gg = s.loc[idx], gg.loc[idx].astype(int)
        rho = spearmanr(s, gg).correlation
        gcol = {2: "#4575b4", 3: "#f58518", 4: "#d62728"}  # ordered grade colours
        for xi, lv in enumerate([2, 3, 4]):
            v = s[gg == lv].values
            ax.scatter(np.full(len(v), xi) + np.random.uniform(-0.12, 0.12, len(v)), v,
                       s=11, alpha=0.65, color=gcol[lv], edgecolors="none")
            ax.hlines(np.median(v), xi - 0.22, xi + 0.22, color="#222", lw=2, zorder=5)
        ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Grade 2", "Grade 3", "Grade 4"])
        ax.text(0.03, 0.97, f"rho = {fmt(rho)}", transform=ax.transAxes, va="top", fontsize=9)
        ax.set_title(disp, loc="left")
    axes[0].set_ylabel("Soft grade score (frozen TCGA axis)")
    fig.tight_layout()
    fig.savefig(FIG + "Figure3_glioma_transfer.tiff", dpi=600, format="tiff",
                bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def fig4_myeloma():
    m = load("myeloma_axis.pkl")["scores"]
    labels = {0: "Normal", 1: "MGUS", 2: "SMM", 3: "MM"}
    cohorts = [("GSE47552", "discovery"), ("GSE6477", "transfer"), ("GSE5900", "transfer")]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.2))
    for ax, (name, role) in zip(axes, cohorts):
        score, stage = m[name]
        s = pd.Series(score); st = pd.to_numeric(pd.Series(stage), errors="coerce")
        idx = s.index.intersection(st.dropna().index)
        s, st = s.loc[idx], st.loc[idx].astype(int)
        rho = spearmanr(s, st).correlation
        scol = {0: "#3b6ea5", 1: "#4daf4a", 2: "#f58518", 3: "#d62728"}  # ordered stage colours
        for lv in sorted(st.unique()):
            v = s[st == lv].values
            ax.scatter(np.full(len(v), lv) + np.random.uniform(-0.12, 0.12, len(v)), v,
                       s=11, alpha=0.65, color=scol[lv], edgecolors="none")
            ax.hlines(np.median(v), lv - 0.22, lv + 0.22, color="#222", lw=2, zorder=5)
        ax.set_xticks(sorted(st.unique())); ax.set_xticklabels([labels[i] for i in sorted(st.unique())])
        ax.text(0.03, 0.97, f"rho = {fmt(rho)}", transform=ax.transAxes, va="top", fontsize=9)
        ax.set_title(f"{name}\n{role}", loc="left")
    axes[0].set_ylabel("Soft staging score (0=Normal, 3=MM)")
    fig.tight_layout()
    fig.savefig(FIG + "Figure5_myeloma_axis.tiff", dpi=600, format="tiff",
                bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


if __name__ == "__main__":
    fig1_survival()
    fig2_transfer()
    fig4_myeloma()
    print("Figures 1, 2 and 4 written to figures/. Figure 3 is produced by 05_crc_cms_negative_control.py.")
