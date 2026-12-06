# Revision guide — glioma soft-membership study (MDPI *Diagnostics*)

Everything needed to answer reviewers and rebuild the submission is in this repository. This guide says where each piece is and how to regenerate it. Nothing depends on files outside this folder.

## What is where

| You need to… | File(s) |
|---|---|
| Read the current submission | `manuscript/manuscript.docx` (+ `.pdf`), `manuscript/supplementary.docx` (+ `.pdf`), `manuscript/cover_letter.docx` (+ `.pdf`) |
| Edit the manuscript text, tables, references, equations | `manuscript/build/build_manuscript.js` (regenerates `manuscript.docx`) |
| Edit the supplementary | `manuscript/build/build_supplementary.js` |
| Edit the cover letter | `manuscript/build/build_coverletter.js` |
| Re-check citation / figure / table order | `manuscript/build/check_citation_figure_order.py` |
| Regenerate the pipeline schematic (Figure 1) | `code/08_make_framework_figure.py` |
| Regenerate the data figures (Figures 2–5) | `code/07_make_figures.py` |
| Re-run the analysis (any result) | `code/01`–`code/06` + `code/utils_softmembership.py` |
| Re-pull raw data from the public sources | `scripts_data_pull/` + `data/DATA_SOURCES.md` |
| The raw and processed data | `data/raw_pulls/`, `data/processed/` (large expression matrices included in this archive) |
| The 600 dpi figures as submitted | `figures/Figure1..5_*.tiff` |

## Rebuild the manuscript (most common revision task)

Requires Node.js with the `docx` package (`npm install docx` once).

```bash
cd manuscript/build
node build_manuscript.js       # writes manuscript.docx in this folder
node build_supplementary.js    # writes supplementary.docx
node build_coverletter.js      # writes cover_letter.docx
# move the rebuilt files up to manuscript/ when you are happy with them
```

The builder embeds the figure PNGs from `manuscript/build/figures_png/` using a path relative to the script, so it runs from any location. To change a figure in the manuscript, regenerate it (below), copy the new PNG into `manuscript/build/figures_png/` with the same name, and, if its pixel dimensions changed, update the width/height in the matching `FIG(...)` call so it is not distorted.

Render to PDF and check it visually (LibreOffice):

```bash
soffice --headless --convert-to pdf manuscript.docx
```

## Re-check citation, figure and table order

```bash
cd manuscript/build
pandoc -t plain ../manuscript.docx -o /tmp/ms.txt   # or point at a freshly built docx
python3 check_citation_figure_order.py              # expects /tmp/ms.txt
```

It confirms references appear in strict 1..N first-appearance order with none missing, and that figures and tables are cited in order. Run it after any edit that adds, removes or reorders a citation, figure or table.

## Regenerate figures (600 dpi TIFF + PNG preview)

```bash
cd code
python3 08_make_framework_figure.py   # Figure 1 schematic -> figures/Figure1_framework.tiff + .png
python3 07_make_figures.py            # Figures 2-5 from processed data in data/processed/
```

Figure rules to keep: no overlapping elements, legible text, a true minus sign (−, not a hyphen) for negatives, export at 600 dpi as TIFF. After regenerating, copy the PNG preview into `manuscript/build/figures_png/` if you want it embedded in the rebuilt manuscript.

## Re-run an analysis result

All results come from `code/01`–`code/06`, which import `code/utils_softmembership.py` (the leak-free `SoftMembershipGrader`). The processed inputs are in `data/processed/`. If a reviewer asks for a sensitivity analysis (for example a different number of genes or a different fuzzifier), change the parameter in the relevant script and re-run; every number in the manuscript is reproducible this way.

## Where every quoted number comes from

- Held-out C-index values (Table 4, Results 4.2–4.3, Discussion, Conclusions): `code/02_glioma_softmembership_cv.py` and `code/03_glioma_external_cgga.py`; full means and standard deviations in Supplementary Table S1.
- Cross-platform transfer (Results 4.4): `code/04_glioma_crossplatform_transfer.py`.
- Colorectal negative control (Results 4.5, Supplementary Table S2): `code/05_crc_cms_negative_control.py`.
- Myeloma axis recovery (Results 4.6): `code/06_myeloma_axis_recovery.py`.
- Transferred grade-axis genes (Supplementary Table S3): produced in `code/04`.

## Before resubmission

- [ ] Manuscript rebuilt and rendered; read the PDF end to end.
- [ ] `check_citation_figure_order.py` passes.
- [ ] Any new reference checked against the original (real, correct volume/page/author, not retracted).
- [ ] Figures regenerated at 600 dpi with true minus signs; no overlap, no clipping.
- [ ] Supplementary is tables and figures only, each cited in order.
- [ ] Correspondence emails confirmed; funding/acknowledgement statement set.
- [ ] Point-by-point response to reviewers written; changes in the manuscript match it.
- [ ] Commit with author name only (no AI co-author trailers) and push to github.com/SAH-ML.

## Environment

- Python: see `requirements.txt` (numpy, pandas, scipy, scikit-learn, scikit-fuzzy, lifelines, matplotlib). Record exact versions with `pip freeze` when you re-run.
- Node: `docx` package for the manuscript builders.
- Document rendering: LibreOffice (`soffice`), optional `pandoc` for the order check.
