# Interpretable Fuzzy Soft-Membership Transcriptomic Grade for Glioma

Code, data and submission files for the study:

> **Interpretable Machine Learning for Glioma Prognostication: A Fuzzy Soft-Membership Transcriptomic Grade Adds Value Beyond Histological Grade and IDH**
> Asif Hassan Syed, Ahmad AbdulQadir AlRababah, Altyeb Altaher Taha, Abubakar Elsafi, Ahmed Hamza Osman, Yakubu Suleiman Baguda and Hani Moaiteq Aljahdali.
> Faculty of Computing and Information Technology in Rabigh, King Abdulaziz University, Jeddah, Saudi Arabia; and College of Computer Science and Engineering, University of Jeddah, Saudi Arabia.
>
> Submitted to *Machine Learning and Knowledge Extraction* (MAKE, MDPI).

## Summary

A continuous, interpretable transcriptomic grade is built for diffuse glioma by giving each tumour a fuzzy soft membership across ordered grade prototypes and summing the memberships into one score. Every outcome-aware step (gene standardisation, feature selection, prototype estimation) is fitted on training data only, so the score is estimated without leakage. The score adds prognostic value beyond histological grade (held-out C-index 0.838 to 0.853 in TCGA; 0.740 to 0.764 in CGGA) and a smaller increment beyond grade and IDH (0.856 to 0.861; 0.774 to 0.782). It replicates on one external array cohort (GSE16011, Spearman rho 0.52) and fails on another through a technical batch effect (REMBRANDT, rho -0.07). For discrete colorectal molecular subtypes the method adds almost nothing, which shows the benefit is specific to ordered biological processes.

## Repository layout

```
.
|-- code/                         analysis scripts, run in numeric order
|   |-- utils_softmembership.py   the leak-free soft-membership grader
|   |-- 01_pull_data.py           orchestrates the public-data pulls
|   |-- 02_glioma_softmembership_cv.py       TCGA discovery (Table 4, Figure 2)
|   |-- 03_glioma_external_cgga.py           CGGA external validation
|   |-- 04_glioma_crossplatform_transfer.py  GSE16011 / REMBRANDT (Figure 3)
|   |-- 05_crc_cms_negative_control.py       colorectal negative control (Figure 4)
|   |-- 06_myeloma_axis_recovery.py          myeloma axis recovery (Figure 5)
|   |-- 07_make_figures.py                   rebuild result figures from processed data
|   `-- 08_make_framework_figure.py          rebuild the Figure 1 pipeline schematic
|-- scripts_data_pull/            plugin-free fetchers for TCGA, CGGA, GEO
|-- data/
|   |-- raw_pulls/                cohort expression and clinical tables
|   |-- processed/                result objects and CMS/NTP outputs
|   `-- DATA_SOURCES.md           every accession and URL
|-- figures/                      600 dpi TIFF figures (Figure1..Figure5)
|-- manuscript/                   final submission files (docx + pdf)
|   |-- manuscript_MDPI.docx/pdf      main manuscript, MAKE template
|   |-- supplementary_MDPI.docx/pdf   Tables S1-S3 + software/data notes
|   |-- cover_letter.docx/pdf         cover letter addressed to MAKE
|   `-- build/                        scripts that regenerate the submission files
|-- requirements.txt
|-- REVISION_GUIDE.md             what to do at the revision stage
`-- LICENSE
```

## Reproducing the results

```bash
pip install -r requirements.txt
cd code
python 02_glioma_softmembership_cv.py      # TCGA discovery
python 03_glioma_external_cgga.py          # CGGA external
python 04_glioma_crossplatform_transfer.py # cross-platform transfer
python 05_crc_cms_negative_control.py      # colorectal negative control
python 06_myeloma_axis_recovery.py         # myeloma axis recovery
python 07_make_figures.py                  # rebuild result figures
python 08_make_framework_figure.py         # rebuild the pipeline schematic
```

The scripts are the reference implementation of the methods in the paper. The processed result objects in `data/processed/` let `07_make_figures.py` rebuild every result figure without re-running the full analysis. The clinical tables expose harmonised columns (`grade`, `age`, `os_time`, `os_event`, `idh`, `stage`); see `data/DATA_SOURCES.md`.

## Software

Python 3 with NumPy (>=1.23), pandas (>=1.5), SciPy (>=1.9), scikit-learn (>=1.2), scikit-fuzzy (>=0.4), lifelines (>=0.27) and Matplotlib (>=3.6). Exact minimums are pinned in `requirements.txt`. A fixed random seed is used throughout.

## Data

All data are public: TCGA (via cBioPortal), CGGA (CGGA portal), and GEO series GSE16011, GSE108474 (REMBRANDT), GSE39582, GSE47552, GSE6477 and GSE5900. See `data/DATA_SOURCES.md` for accessions and URLs. The two largest raw expression matrices (`data/raw_pulls/glioma_rsem_csv.gz`, `cgga693_expression.csv.gz`) are excluded from version control by `.gitignore`; they are re-downloadable from the sources above or regenerable with `scripts_data_pull/`.

## License

Released under the MIT License (see `LICENSE`).
