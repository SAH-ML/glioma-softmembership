#!/usr/bin/env python3
"""
Pull CGGA glioma RNA-seq (mRNAseq_693) for external survival validation of the
glioma soft grade-membership axis. CGGA carries WHO grade, IDH status,
1p/19q, and overall survival per patient.

Run in Google Colab or any computer with internet:
  pip install requests pandas
  python pull_cgga_glioma.py

Writes 2 files; upload both to the study chat:
  cgga693_expression.csv.gz   genes (symbols) x samples, RSEM FPKM
  cgga693_clinical.csv        samples x clinical (Grade, OS, Censor, IDH, 1p19q, Age, PRS_type)

To also grab the second batch, set DATASET = "mRNAseq_325" and run again.
"""
import requests, zipfile, io, pandas as pd

DATASET = "mRNAseq_693"          # or "mRNAseq_325"
DATE = "20200506"
BASE = "https://www.cgga.org.cn/download?file=download/%s/%s&type=%s&time=%s"

def fetch(fname, typ):
    url = BASE % (DATE, fname, typ, DATE)
    print("downloading", fname)
    r = requests.get(url, timeout=900, headers={"User-Agent": "Mozilla/5.0"})
    r.raise_for_status()
    z = zipfile.ZipFile(io.BytesIO(r.content))
    inner = z.namelist()[0]
    return pd.read_csv(z.open(inner), sep="\t")

exp = fetch("CGGA.%s.RSEM-genes.%s.txt.zip" % (DATASET, DATE), DATASET)
clin = fetch("CGGA.%s_clinical.%s.txt.zip" % (DATASET, DATE), DATASET + "_clinical")

exp = exp.set_index(exp.columns[0])          # first column = Gene_Name
exp.index.name = "gene"
print("expression:", exp.shape, "(genes x samples)")
print("clinical columns:", list(clin.columns))
print("grade values:", clin.filter(like="Grade").iloc[:, 0].value_counts(dropna=False).to_dict()
      if any("Grade" in c for c in clin.columns) else "no Grade column")

exp.to_csv("cgga693_expression.csv.gz", compression="gzip")
clin.to_csv("cgga693_clinical.csv", index=False)
print("DONE -> upload cgga693_expression.csv.gz and cgga693_clinical.csv")
