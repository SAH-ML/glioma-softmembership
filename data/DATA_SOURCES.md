# Data sources — Fuzzy soft-membership continuum staging

All datasets are public. The cBioPortal and CGGA pulls are preserved here in
`raw_pulls/` because cBioPortal expression is access-gated and CGGA needs its
portal; the GEO cohorts are freely re-downloadable with `fetch_geo_cohorts.py`.

## Preserved in raw_pulls/
- tcga_crc_rsem.csv, tcga_crc_zscores_diploid.csv, tcga_crc_clinical.csv,
  tcga_crc_mutations.csv  -- TCGA colorectal, cBioPortal coadread_tcga_pan_can_atlas_2018.
- glioma_rsem_csv.gz, glioma_clinical.csv, glioma_mutations.csv -- TCGA glioma,
  cBioPortal lgg_tcga_pan_can_atlas_2018 + gbm_tcga_pan_can_atlas_2018 (RSEM, grade, SUBTYPE/IDH, OS).
- cgga693_expression.csv.gz, cgga693_clinical.csv -- CGGA mRNAseq_693 (cgga.org.cn; grade WHO II/III/IV, OS, Censor, IDH, 1p19q).

## Re-downloadable from GEO (run fetch_geo_cohorts.py)
- GSE39582 -- colorectal (Marisa), 566, HG-U133 Plus 2.
- GSE47552 / GSE5900 / GSE6477 -- myeloma MGUS/SMM/MM (Gene ST / U133 Plus 2 / U133A).
- GSE16011 -- glioma (Gravendeel), 284, BrainArray entrez IDs.
- GSE108474 -- REMBRANDT glioma (Gusev), 550, U133 Plus 2.

## processed/
Analysis-ready outputs: NTP CMS labels (ntp_cms.csv, tcga_ntp_cms.csv), CMScaller
templates (templates.CMS.rda), GPL570 probe map, marker panels, and the result
pickles for every figure (glioma_surv.pkl, cgga_surv.pkl, glioma_transfer.pkl,
myeloma_axis.pkl). Large collapsed gene matrices were dropped to keep the archive
small; regenerate them with the analysis code from the raw files.
