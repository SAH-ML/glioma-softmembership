#!/usr/bin/env python3
"""
Pull TCGA glioma (LGG + GBM, PanCancer Atlas) from cBioPortal for the fuzzy
grade-continuum study. Run in a session WITHOUT the science plugins, or on any
computer / Google Colab with internet.

  pip install requests pandas        (Colab already has both)
  python pull_tcga_glioma.py

Writes 3 files; upload all to the study chat:
  glioma_rsem.csv.gz    genes (Entrez + symbol) x samples, RSEM, LGG + GBM merged
  glioma_clinical.csv   samples x clinical (study, GRADE, SUBTYPE, OS/PFS, AGE, histology)
  glioma_mutations.csv  IDH1 / IDH2 status per sample

Note: this pulls the whole protein-coding transcriptome for ~674 samples in
gene-chunks, so it takes roughly 10-20 minutes and downloads a few hundred MB.
Let it run; it prints progress per chunk.
"""
import requests, pandas as pd, sys

B = "https://www.cbioportal.org/api"
STUDIES = ["lgg_tcga_pan_can_atlas_2018", "gbm_tcga_pan_can_atlas_2018"]
CHUNK = 2000
S = requests.Session()

def get(p, **kw):
    r = S.get(B + p, timeout=180, **kw); r.raise_for_status(); return r.json()
def post(p, body):
    r = S.post(B + p, json=body, timeout=600); r.raise_for_status(); return r.json()
def chunks(xs, n):
    for i in range(0, len(xs), n): yield xs[i:i+n]

print("1. listing protein-coding genes ...")
genes, page = [], 0
while True:
    g = get("/genes", params={"geneType": "protein-coding", "projection": "SUMMARY",
                              "pageSize": 10000, "pageNumber": page})
    if not g: break
    genes += g; page += 1
    if len(g) < 10000: break
entrez = sorted({x["entrezGeneId"] for x in genes})
ent2sym = {x["entrezGeneId"]: x["hugoGeneSymbol"] for x in genes}
print("   %d protein-coding genes" % len(entrez))

def clinical(study, kind):
    out, page = [], 0
    while True:
        c = get("/studies/" + study + "/clinical-data",
                params={"clinicalDataType": kind, "projection": "DETAILED",
                        "pageSize": 10000, "pageNumber": page})
        out += c; page += 1
        if len(c) < 10000: break
    return out

mats, clins, muts = [], [], []
for study in STUDIES:
    print("2. study", study)
    profs = get("/studies/" + study + "/molecular-profiles")
    rsem = [p["molecularProfileId"] for p in profs
            if p.get("molecularAlterationType") == "MRNA_EXPRESSION"
            and p.get("datatype") == "CONTINUOUS" and "rna_seq_v2" in p["molecularProfileId"]][0]
    mutp = [p["molecularProfileId"] for p in profs
            if p.get("molecularAlterationType") == "MUTATION_EXTENDED"][0]
    sls = get("/studies/" + study + "/sample-lists")
    sl = [s["sampleListId"] for s in sls if "rna_seq_v2_mrna" in s["sampleListId"]][0]
    print("   RSEM:", rsem, "| samples list:", sl)

    parts = []
    for i, ch in enumerate(chunks(entrez, CHUNK)):
        md = post("/molecular-profiles/" + rsem + "/molecular-data/fetch",
                  {"entrezGeneIds": ch, "sampleListId": sl})
        if md:
            df = pd.DataFrame([{"e": d["entrezGeneId"], "s": d["sampleId"], "v": d["value"]} for d in md])
            parts.append(df.pivot_table(index="e", columns="s", values="v"))
        print("   expr chunk %d (%d genes) done" % (i + 1, len(ch)))
    M = pd.concat(parts)
    mats.append(M)
    exp_samples = list(M.columns)
    print("   expression: %d genes x %d samples" % (M.shape[0], M.shape[1]))

    # clinical
    sam = get("/studies/" + study + "/samples")
    s2p = {s["sampleId"]: s["patientId"] for s in sam}
    pat = pd.DataFrame(clinical(study, "PATIENT")); sm = pd.DataFrame(clinical(study, "SAMPLE"))
    cp = pat.pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(pat) else pd.DataFrame()
    cs = sm.pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(sm) else pd.DataFrame()
    cl = pd.DataFrame(index=exp_samples); cl.index.name = "sample"; cl["study"] = study
    cl["patientId"] = [s2p.get(s) for s in cl.index]
    if len(cs): cl = cl.join(cs, how="left")
    if len(cp): cl = cl.join(cp, on="patientId", how="left", rsuffix="_pat")
    clins.append(cl)

    # IDH1 / IDH2 mutation status
    gm = post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", ["IDH1", "IDH2"])
    e = {x["hugoGeneSymbol"]: x["entrezGeneId"] for x in gm}
    mut = post("/molecular-profiles/" + mutp + "/mutations/fetch",
               {"entrezGeneIds": list(e.values()), "sampleListId": sl})
    mt = pd.DataFrame(index=exp_samples); mt.index.name = "sample"; mt["study"] = study
    for sym, ei in e.items():
        hit = {d["sampleId"]: d.get("proteinChange", "mut") for d in mut if d["entrezGeneId"] == ei}
        mt[sym + "_status"] = ["M" if s in hit else "WT" for s in mt.index]
        mt[sym + "_change"] = [hit.get(s, "") for s in mt.index]
    muts.append(mt)

print("3. merging LGG + GBM on common genes ...")
common = sorted(set.intersection(*[set(M.index) for M in mats]))
EXP = pd.concat([M.loc[common] for M in mats], axis=1)
EXP.insert(0, "symbol", [ent2sym.get(e, "") for e in EXP.index])
EXP.to_csv("glioma_rsem.csv.gz", compression="gzip")
pd.concat(clins).to_csv("glioma_clinical.csv")
pd.concat(muts).to_csv("glioma_mutations.csv")
print("   expression %d genes x %d samples" % (EXP.shape[0], EXP.shape[1] - 1))
print("DONE -> upload glioma_rsem.csv.gz, glioma_clinical.csv, glioma_mutations.csv")
