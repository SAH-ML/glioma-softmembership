#!/usr/bin/env python3
"""
Pull TCGA colorectal data from cBioPortal for the fuzzy CMS subtyping study.
Run in a session WITHOUT the science plugins (the plain chat where the
molecular-profiles test returned normal JSON), or on any computer with internet.

Needs: requests, pandas   ->   pip install requests pandas
Writes 4 files next to the script; upload all of them back to the study chat:
  tcga_crc_rsem.csv             genes (Entrez + symbol) x samples, RSEM, for the real analysis
  tcga_crc_zscores_diploid.csv  same genes, z-vs-diploid, to reproduce the 68% number
  tcga_crc_clinical.csv         samples x clinical (stage, OS/DFS/PFS, MSI, location)
  tcga_crc_mutations.csv        KRAS / BRAF / TP53 status per sample

Default study is the PanCancer Atlas cohort. For the legacy numbers set
STUDY = "coadread_tcga" and run again.
"""
import requests, pandas as pd

B = "https://www.cbioportal.org/api"
STUDY = "coadread_tcga_pan_can_atlas_2018"   # legacy: "coadread_tcga"
S = requests.Session()
def get(p, **kw):
    r = S.get(B + p, timeout=120, **kw); r.raise_for_status(); return r.json()
def post(p, body):
    r = S.post(B + p, json=body, timeout=300); r.raise_for_status(); return r.json()

TEMPLATE_ENTREZ = [19, 21, 218, 220, 250, 251, 287, 309, 312, 313, 316, 322, 330, 333, 348, 360, 362, 374, 430, 478, 489, 493, 558, 576, 586, 644, 655, 684, 745, 768, 771, 793, 794, 860, 1000, 1009, 1045, 1050, 1056, 1080, 1152, 1244, 1284, 1291, 1292, 1299, 1307, 1373, 1382, 1396, 1397, 1400, 1469, 1474, 1490, 1510, 1514, 1515, 1545, 1555, 1577, 1591, 1602, 1604, 1612, 1627, 1644, 1756, 1800, 1803, 1809, 1813, 1820, 1825, 1846, 1917, 2009, 2014, 2026, 2043, 2051, 2069, 2119, 2121, 2149, 2168, 2192, 2200, 2232, 2260, 2263, 2273, 2302, 2316, 2318, 2537, 2564, 2571, 2669, 2736, 2737, 2786, 2817, 2878, 2908, 2984, 3158, 3169, 3294, 3306, 3339, 3383, 3397, 3400, 3433, 3434, 3437, 3485, 3489, 3549, 3554, 3576, 3624, 3659, 3678, 3708, 3775, 3853, 3872, 3897, 3908, 3910, 3913, 3934, 3960, 4015, 4016, 4017, 4038, 4052, 4054, 4061, 4069, 4093, 4128, 4129, 4130, 4131, 4147, 4163, 4224, 4240, 4277, 4311, 4323, 4354, 4501, 4502, 4583, 4599, 4628, 4644, 4811, 4854, 4923, 4939, 4973, 4982, 5054, 5069, 5095, 5098, 5099, 5152, 5176, 5243, 5265, 5266, 5268, 5284, 5311, 5321, 5328, 5332, 5360, 5366, 5376, 5551, 5655, 5698, 5732, 5783, 5789, 5797, 5800, 5802, 5865, 5874, 5881, 5909, 5918, 5937, 5947, 5962, 5999, 6275, 6300, 6320, 6331, 6337, 6369, 6374, 6398, 6484, 6505, 6507, 6508, 6515, 6549, 6550, 6591, 6594, 6608, 6624, 6690, 6695, 6772, 6890, 6925, 6935, 7020, 7031, 7033, 7041, 7042, 7057, 7074, 7077, 7078, 7089, 7104, 7105, 7106, 7127, 7138, 7145, 7169, 7298, 7345, 7379, 7431, 7453, 7477, 7481, 7786, 7850, 7852, 7857, 7991, 8061, 8120, 8321, 8406, 8460, 8482, 8492, 8506, 8537, 8542, 8572, 8618, 8638, 8671, 8728, 8777, 8828, 8829, 8836, 8854, 8856, 8910, 8933, 8942, 8991, 9180, 9245, 9246, 9260, 9271, 9314, 9369, 9415, 9444, 9469, 9532, 9547, 9590, 9636, 9734, 9751, 9823, 9828, 9853, 9891, 9900, 9902, 10000, 10020, 10076, 10090, 10110, 10123, 10144, 10160, 10223, 10267, 10272, 10395, 10396, 10398, 10409, 10417, 10418, 10437, 10451, 10468, 10551, 10562, 10580, 10595, 10634, 10643, 10656, 10687, 10769, 10810, 10814, 10840, 10874, 10979, 11012, 11211, 11228, 11240, 11245, 11259, 11346, 22808, 22824, 22873, 22943, 23022, 23048, 23158, 23179, 23208, 23255, 23305, 23314, 23331, 23345, 23359, 23363, 23452, 23475, 23612, 23650, 23657, 23705, 23780, 24146, 25758, 25937, 25984, 26049, 26064, 26232, 26353, 27035, 27063, 27092, 27132, 27165, 27244, 27286, 27445, 28234, 28951, 29015, 29842, 29965, 29969, 29974, 30811, 50515, 50810, 50861, 51083, 51090, 51176, 51177, 51226, 51313, 51316, 51393, 51435, 51442, 51704, 54474, 54507, 54509, 54576, 54739, 54809, 54825, 54866, 54894, 55034, 55107, 55243, 55323, 55607, 55714, 55872, 56100, 56101, 56937, 56938, 56944, 56967, 57158, 57198, 57211, 57476, 57535, 58530, 60681, 63928, 63967, 64116, 64220, 64772, 79083, 79413, 79642, 79745, 79772, 79776, 79901, 79919, 80014, 80114, 80144, 80183, 80307, 80781, 81493, 81606, 81617, 83604, 84168, 84617, 84951, 85360, 89795, 89927, 90993, 92211, 113146, 116496, 140885, 158471, 196403, 201501, 219699, 220134, 257407, 266977, 284119, 347902, 389136, 400451, 728215]
PANELS = {"CMS1_immune": "CXCL9,CXCL10,CXCL11,GZMB,IDO1,HLA-DRA,STAT1,IRF1,CD8A,GBP1,PRF1", "CMS2_canonical": "MYC,AXIN2,ASCL2,LGR5,EPHB2,SOX9,ETV4,DKK4,NOTUM,RNF43", "CMS3_metabolic": "PCK1,FABP1,CA1,CA2,GUCA2A,GUCA2B,MS4A12,CLCA4,SLC26A3", "CMS4_mesench": "ZEB1,VIM,FN1,SPARC,TAGLN,POSTN,THBS2,FAP,TGFB1,COL1A1,COL3A1,ZEB2"}

print("study:", STUDY)
profs = get("/studies/" + STUDY + "/molecular-profiles")
def pick(pred):
    h = [p["molecularProfileId"] for p in profs if pred(p)]
    return h[0] if h else None
rsem = pick(lambda p: p.get("molecularAlterationType")=="MRNA_EXPRESSION"
            and p.get("datatype")=="CONTINUOUS" and "rna_seq_v2" in p["molecularProfileId"])
zdip = pick(lambda p: p.get("datatype")=="Z-SCORE" and "rna_seq_v2" in p["molecularProfileId"]
            and "all_sample" not in p["molecularProfileId"])
mutp = pick(lambda p: p.get("molecularAlterationType")=="MUTATION_EXTENDED")
sls = get("/studies/" + STUDY + "/sample-lists")
sl = [s["sampleListId"] for s in sls if "rna_seq_v2_mrna" in s["sampleListId"]][0]
print("  RSEM:", rsem, "| z-diploid:", zdip, "| samples:", sl)

marker = sorted({g for v in PANELS.values() for g in v.split(",")})
gm = post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", marker + ["KRAS","BRAF","TP53"])
sym2ent = {x["hugoGeneSymbol"]: x["entrezGeneId"] for x in gm}
entrez = sorted(set(TEMPLATE_ENTREZ) | {sym2ent[g] for g in marker if g in sym2ent})
allg = post("/genes/fetch?geneIdType=ENTREZ_GENE_ID", [str(e) for e in entrez])
ent2sym = {x["entrezGeneId"]: x["hugoGeneSymbol"] for x in allg}
print("  pulling", len(entrez), "genes (483 templates + markers)")

def matrix(profile):
    md = post("/molecular-profiles/" + profile + "/molecular-data/fetch",
              {"entrezGeneIds": entrez, "sampleListId": sl})
    df = pd.DataFrame([{"entrez": d["entrezGeneId"], "sample": d["sampleId"], "v": d["value"]} for d in md])
    M = df.pivot_table(index="entrez", columns="sample", values="v")
    M.insert(0, "symbol", [ent2sym.get(e, "") for e in M.index])
    return M

matrix(rsem).to_csv("tcga_crc_rsem.csv"); print("  wrote tcga_crc_rsem.csv")
if zdip:
    matrix(zdip).to_csv("tcga_crc_zscores_diploid.csv"); print("  wrote tcga_crc_zscores_diploid.csv")

samples = get("/studies/" + STUDY + "/samples")
s2p = {s["sampleId"]: s["patientId"] for s in samples}
def clinical(kind):
    out, page = [], 0
    while True:
        c = get("/studies/" + STUDY + "/clinical-data",
                params={"clinicalDataType": kind, "projection": "DETAILED",
                        "pageSize": 10000, "pageNumber": page})
        out += c; page += 1
        if len(c) < 10000: break
    return out
pat = pd.DataFrame(clinical("PATIENT")); sam = pd.DataFrame(clinical("SAMPLE"))
cp = pat.pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(pat) else pd.DataFrame()
cs = sam.pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(sam) else pd.DataFrame()
exp_samples = [c for c in pd.read_csv("tcga_crc_rsem.csv", nrows=0).columns if c not in ("entrez","symbol")]
clin = pd.DataFrame(index=exp_samples); clin.index.name = "sample"
clin["patientId"] = [s2p.get(s) for s in clin.index]
if len(cs): clin = clin.join(cs, how="left")
if len(cp): clin = clin.join(cp, on="patientId", how="left", rsuffix="_pat")
clin.to_csv("tcga_crc_clinical.csv"); print("  wrote tcga_crc_clinical.csv  (" + str(clin.shape[1]) + " attributes)")

try:
    e = {k: sym2ent[k] for k in ["KRAS","BRAF","TP53"] if k in sym2ent}
    mut = post("/molecular-profiles/" + mutp + "/mutations/fetch",
               {"entrezGeneIds": list(e.values()), "sampleListId": sl})
    mt = pd.DataFrame(index=exp_samples); mt.index.name = "sample"
    for s_, ei in e.items():
        hit = {d["sampleId"] for d in mut if d["entrezGeneId"]==ei}
        mt[s_+"_mut"] = ["M" if s in hit else "WT" for s in mt.index]
    mt.to_csv("tcga_crc_mutations.csv"); print("  wrote tcga_crc_mutations.csv")
except Exception as ex:
    print("  mutations skipped:", type(ex).__name__, str(ex)[:120])
print("\nDONE -> upload the CSV files to the study chat.")
