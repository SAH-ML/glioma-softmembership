#!/usr/bin/env python3
"""Figure 1: leak-free fuzzy soft-membership transcriptomic grading pipeline.
Schematic with precise geometry. Larger, readable text; box heights computed
from their text so no line touches an edge; a single vertical arrow fills each
gap and is centred on the shared box centre; the cohorts-to-step-1 gap is wide
enough that the leakage caption and the arrow do not overlap; the canvas sizes
itself to the content with margins so the last box is never clipped.
Outputs 600 dpi TIFF and a PNG preview.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ---- palette ----
NAVY  = "#1f3a56"; BLUEF = "#e8eef5"
TEAL  = "#2a7d6f"; TEALF = "#e3efec"
GOLD  = "#9c7a1e"; GOLDF = "#fbf4e4"; GOLDT = "#7a5e12"
BODY  = "#243442"; ARROW = "#33475b"

plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "ps.fonttype": 42})

# ---- scale: fig width 11 in over 120 x-units => 1 unit = 6.6 pt ----
FIGW, W = 11.0, 120.0
MAIN_TITLE_PT, TITLE_PT, BODY_PT = 17.0, 14.5, 12.0
INT_TITLE_PT, CAP_PT = 15.0, 12.0
TOP_PAD, TITLE_GAP, LINE_H, BOT_PAD = 2.4, 3.6, 3.2, 2.8

fig = plt.figure()
ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")

def box_height(body_lines):
    return TOP_PAD + TITLE_GAP + max(len(body_lines), 1) * LINE_H + BOT_PAD

def draw_box(x, y_top, w, body_lines, title, *, fill=BLUEF, edge=NAVY, tcol=NAVY, lw=2.0, h=None):
    if h is None:
        h = box_height(body_lines)
    y_bot = y_top - h
    ax.add_patch(FancyBboxPatch((x, y_bot), w, h, boxstyle="round,pad=0,rounding_size=1.8",
                 linewidth=lw, edgecolor=edge, facecolor=fill, mutation_aspect=1))
    cx = x + w / 2.0
    ax.text(cx, y_top - TOP_PAD, title, ha="center", va="top", fontsize=TITLE_PT, fontweight="bold", color=tcol)
    yb = y_top - TOP_PAD - TITLE_GAP
    for ln in body_lines:
        ax.text(cx, yb, ln, ha="center", va="top", fontsize=BODY_PT, color=BODY); yb -= LINE_H
    return y_bot

def arrow(xc, y_from, y_to):
    ax.add_patch(FancyArrowPatch((xc, y_from), (xc, y_to), arrowstyle="-|>", mutation_scale=22,
                 shrinkA=0, shrinkB=0, linewidth=2.2, color=ARROW, joinstyle="miter"))

# ---- geometry ----
LX, LW = 4.0, 56.0
WX, WW = 4.0, 112.0
RX, RW = 64.0, 52.0
lcx, wcx = LX + LW / 2.0, WX + WW / 2.0
GAP, GAP_COH = 5.0, 15.0

TOP = 0.0
ax.text(W / 2.0, TOP, "Leak-free fuzzy soft-membership transcriptomic grading pipeline",
        ha="center", va="top", fontsize=MAIN_TITLE_PT, fontweight="bold", color=NAVY)

y = TOP - 7.5
coh_bot = draw_box(WX, y, WW,
    ["Discovery: TCGA diffuse glioma (n = 674)",
     "External: CGGA (693), GSE16011 (268), REMBRANDT (320)",
     "Controls: TCGA-CRC, GSE39582; myeloma GSE47552 / 6477 / 5900"],
    "Transcriptomic cohorts (matched by Entrez ID)")

# leakage caption: just below the cohorts box, clear of its edge; arrow lives lower in the gap
ax.text(LX + 1.0, coh_bot - 3.2, "Fitted on training folds only (no leakage)",
        ha="left", va="top", fontsize=CAP_PT, style="italic", color=TEAL)

step1_top = coh_bot - GAP_COH
arrow(lcx, coh_bot - 8.0, step1_top)   # sits below the caption, above step 1

steps = [
    ("1. Per-gene standardisation", ["z-score on training folds only"], BLUEF, NAVY, NAVY),
    ("2. Supervised gene selection", ["top 150 genes by |Spearman|, train"], BLUEF, NAVY, NAVY),
    ("3. Ordered grade prototypes", ["mean profile per grade (2 < 3 < 4)"], BLUEF, NAVY, NAVY),
    ("4. Fuzzy c-means membership", ["membership vector u_k, fuzzifier m = 2"], BLUEF, NAVY, NAVY),
    ("5. Continuous soft grade score", ["score = Σ k·u_k  (expected grade)"], TEALF, TEAL, TEAL),
]
y = step1_top
step_bots = []
prev = None
for title, body, fill, edge, tcol in steps:
    if prev is not None:
        arrow(lcx, prev, y)
    b = draw_box(LX, y, LW, body, title, fill=fill, edge=edge, tcol=tcol)
    step_bots.append(b); prev = b; y = b - GAP
step5_bot = step_bots[-1]

# interpretability side box, aligned to steps 1-4
int_top, int_bot = step1_top, step_bots[3]
ax.add_patch(FancyBboxPatch((RX, int_bot), RW, int_top - int_bot, boxstyle="round,pad=0,rounding_size=1.8",
             linewidth=2.0, edgecolor=GOLD, facecolor=GOLDF))
ax.text(RX + RW / 2.0, int_top - 3.0, "Interpretability by construction",
        ha="center", va="top", fontsize=INT_TITLE_PT, fontweight="bold", color=GOLDT)
rx = RX + 3.0
yb = int_top - 9.5
for ln in ["The score is a transparent, bounded", "weighted average over an ordered gene axis:"]:
    ax.text(rx, yb, ln, ha="left", va="top", fontsize=BODY_PT, color=BODY); yb -= LINE_H
yb -= 1.6
for b in [["per-tumour membership vector", "(position between grades)"],
          ["ordered, signed gene axis"],
          ["additive score; no post-hoc", "surrogate needed"]]:
    ax.text(rx, yb, "•", ha="left", va="top", fontsize=BODY_PT, color=GOLDT)
    for ln in b:
        ax.text(rx + 3.0, yb, ln, ha="left", va="top", fontsize=BODY_PT, color=BODY); yb -= LINE_H
    yb -= 1.1

# step 6 (full width)
y6 = step5_bot - GAP
arrow(lcx, step5_bot, y6)
step6_bot = draw_box(WX, y6, WW,
    ["Held-out grade recovery (Spearman)   •   nested Cox survival C-index",
     "(age, grade, IDH, score)   •   frozen-axis cross-platform transfer",
     "negative control (CRC CMS)   •   axis-recovery control (myeloma)"],
    "6. Leak-free evaluation (5 × 10 repeated stratified CV)")

# outcome (full width)
y7 = step6_bot - GAP
arrow(wcx, step6_bot, y7)
out_bot = draw_box(WX + 8, y7, WW - 16,
    ["Continuous grade adds prognostic value beyond histological",
     "grade and IDH (externally validated); specific to ordered",
     "processes (null for discrete CRC subtypes)"],
    "Outcome", fill=TEALF, edge=TEAL, tcol=TEAL)

# ---- size canvas to content with margins (1:1 aspect; nothing clipped) ----
MARG = 4.0
ax.set_xlim(0, W)
ax.set_ylim(out_bot - MARG, TOP + MARG)
yr = (TOP + MARG) - (out_bot - MARG)
fig.set_size_inches(FIGW, FIGW * yr / W)

fig.savefig("/home/claude/ms_figs/fig_framework.png", dpi=200, facecolor="white",
            bbox_inches="tight", pad_inches=0.12)
fig.savefig("/home/claude/ms_figs/Figure1_framework.tiff", dpi=600, facecolor="white",
            bbox_inches="tight", pad_inches=0.12, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
print("saved framework figure")
