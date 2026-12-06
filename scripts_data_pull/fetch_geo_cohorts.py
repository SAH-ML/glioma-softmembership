#!/usr/bin/env python3
"""Re-download the GEO series matrices used in the study. Needs requests.
   Run: python fetch_geo_cohorts.py"""
import requests, os
GSE={"GSE39582":"GSE39nnn","GSE47552":"GSE47nnn","GSE5900":"GSE5nnn",
     "GSE6477":"GSE6nnn","GSE16011":"GSE16nnn","GSE108474":"GSE108nnn"}
os.makedirs("geo_raw",exist_ok=True)
for g,stub in GSE.items():
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{g}/matrix/{g}_series_matrix.txt.gz"
    print("downloading",g); r=requests.get(url,timeout=900); r.raise_for_status()
    open(f"geo_raw/{g}_series_matrix.txt.gz","wb").write(r.content)
print("done -> geo_raw/")
