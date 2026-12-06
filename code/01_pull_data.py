"""
01 | Data acquisition.

All data are public. This script documents and orchestrates the pulls; the
individual fetchers live in ../scripts_data_pull/ and were run in a plain Python
session (no plugin) because the compute environment gates some hosts. See
../data/DATA_SOURCES.md for every accession and URL.

  TCGA diffuse glioma  -> scripts_data_pull/pull_tcga_glioma.py   (via cBioPortal)
  TCGA colorectal      -> scripts_data_pull/pull_tcga_crc.py      (via cBioPortal)
  CGGA mRNAseq_693     -> scripts_data_pull/pull_cgga_glioma.py   (CGGA portal)
  GEO array cohorts    -> scripts_data_pull/fetch_geo_cohorts.py
     GSE16011, GSE108474 (REMBRANDT), GSE39582, GSE47552, GSE6477, GSE5900

Outputs land in ../data/raw_pulls/. Re-running is only needed to refresh the
cohorts; the processed result objects in ../data/processed/ are sufficient to
rebuild every figure with 07_make_figures.py.

Author: Asif Hassan Syed
"""
import os
import runpy

HERE = os.path.dirname(os.path.abspath(__file__))
PULL = os.path.join(HERE, "..", "scripts_data_pull")

STEPS = [
    "pull_tcga_glioma.py",
    "pull_tcga_crc.py",
    "pull_cgga_glioma.py",
    "fetch_geo_cohorts.py",
]


def main():
    for s in STEPS:
        path = os.path.join(PULL, s)
        if not os.path.exists(path):
            print("skip (not found):", s)
            continue
        print("=== running", s, "===")
        runpy.run_path(path, run_name="__main__")


if __name__ == "__main__":
    main()
