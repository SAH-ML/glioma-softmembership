#!/usr/bin/env python3
"""Graft the MDPI template's page frame (headers with logos, footers, A4 margins,
right-to-left section so line numbers sit on the right, continuous line numbering)
onto the generated manuscript, keeping all verified content intact."""
import os, re, shutil, zipfile, sys

MS = sys.argv[1] if len(sys.argv) > 1 else "ms_unpacked"
OUT = sys.argv[2] if len(sys.argv) > 2 else "manuscript_MDPI.docx"
TW = "tmpl2/u/word"
W = os.path.join(MS, "word")
JOURNAL_OLD = "Mach. Learn. Knowl. Extr."
JOURNAL_NEW = "Mach. Learn. Knowl. Extr."

def read(p):
    return open(p, encoding="utf-8").read()
def write(p, s):
    open(p, "w", encoding="utf-8").write(s)

# 1. copy template header/footer parts under non-clashing names, rename journal
parts = {"header1.xml":"mdpihdr1.xml","header2.xml":"mdpihdr2.xml","header3.xml":"mdpihdr3.xml",
         "footer1.xml":"mdpiftr1.xml","footer2.xml":"mdpiftr2.xml"}
for src, dst in parts.items():
    s = read(os.path.join(TW, src))
    s = s.replace(JOURNAL_OLD, JOURNAL_NEW)
    write(os.path.join(W, dst), s)

# 2. copy the first-page header logo images (header3 uses image3.png, image4.png)
os.makedirs(os.path.join(W, "media"), exist_ok=True)
shutil.copy(os.path.join(TW, "media/image3.png"), os.path.join(W, "media/mdpi_logo3.png"))
shutil.copy(os.path.join(TW, "media/image4.png"), os.path.join(W, "media/mdpi_logo4.png"))

# 3. rels for mdpihdr3 (header3 embeds r:embed rId1->image3, rId2->image4)
os.makedirs(os.path.join(W, "_rels"), exist_ok=True)
write(os.path.join(W, "_rels/mdpihdr3.xml.rels"),
      '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
      '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
      '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/mdpi_logo3.png"/>'
      '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/mdpi_logo4.png"/>'
      '</Relationships>')

# 4. document.xml.rels: add header/footer relationships (rId13-17)
rels_p = os.path.join(W, "_rels/document.xml.rels")
rels = read(rels_p)
add = ('<Relationship Id="rId13" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" Target="mdpihdr1.xml"/>'
       '<Relationship Id="rId14" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" Target="mdpihdr2.xml"/>'
       '<Relationship Id="rId15" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" Target="mdpihdr3.xml"/>'
       '<Relationship Id="rId16" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="mdpiftr1.xml"/>'
       '<Relationship Id="rId17" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="mdpiftr2.xml"/>')
rels = rels.replace("</Relationships>", add + "</Relationships>")
write(rels_p, rels)

# 5. [Content_Types].xml: add header/footer overrides (png default already present)
ct_p = os.path.join(MS, "[Content_Types].xml")
ct = read(ct_p)
if 'Extension="png"' not in ct:
    ct = ct.replace("<Types ", '<Types ', 1)
    ct = re.sub(r"(<Types[^>]*>)", r'\1<Default Extension="png" ContentType="image/png"/>', ct, count=1)
ov = ""
for dst, kind in [("mdpihdr1.xml","header"),("mdpihdr2.xml","header"),("mdpihdr3.xml","header"),
                  ("mdpiftr1.xml","footer"),("mdpiftr2.xml","footer")]:
    ov += f'<Override PartName="/word/{dst}" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.{kind}+xml"/>'
ct = ct.replace("</Types>", ov + "</Types>")
write(ct_p, ct)

# 6. document.xml: new sectPr (header/footer refs, line numbers, titlePg, bidi => right-side numbers)
doc_p = os.path.join(W, "document.xml")
doc = read(doc_p)
m = re.search(r"<w:sectPr>(.*?)</w:sectPr>", doc, re.S)
old = m.group(0)
pgsz = re.search(r"<w:pgSz[^/]*/>", old).group(0)
pgmar = re.search(r"<w:pgMar[^/]*/>", old).group(0)
new_sect = ("<w:sectPr>"
    '<w:headerReference w:type="even" r:id="rId13"/>'
    '<w:headerReference w:type="default" r:id="rId14"/>'
    '<w:headerReference w:type="first" r:id="rId15"/>'
    '<w:footerReference w:type="default" r:id="rId16"/>'
    '<w:footerReference w:type="first" r:id="rId17"/>'
    '<w:type w:val="continuous"/>'
    + pgsz + pgmar +
    '<w:lnNumType w:countBy="1" w:distance="255" w:restart="continuous"/>'
    '<w:pgNumType w:start="1"/>'
    '<w:cols w:space="425"/>'
    '<w:titlePg/>'
    '<w:bidi/>'
    '<w:docGrid w:linePitch="360"/>'
    "</w:sectPr>")
doc = doc.replace(old, new_sect)

# 7. force every table left-to-right (section is RTL, so neutralise column flip)
doc = doc.replace("<w:tblPr>", '<w:tblPr><w:bidiVisual w:val="0"/>')
write(doc_p, doc)

# 8. bring in the template's styles so the MDPI_x.y named styles exist in the document
shutil.copy(os.path.join(TW, "styles.xml"), os.path.join(W, "styles.xml"))
shutil.copy(os.path.join(TW, "numbering.xml"), os.path.join(W, "numbering.xml"))
st_p = os.path.join(W, "styles.xml")
st = read(st_p)
# keep body text left-to-right under the RTL section (line numbers stay on the right)
if "<w:pPrDefault><w:pPr>" in st:
    if '<w:bidi' not in st.split("</w:pPrDefault>")[0]:
        st = st.replace("<w:pPrDefault><w:pPr>", '<w:pPrDefault><w:pPr><w:bidi w:val="0"/>', 1)
elif "<w:pPrDefault/>" in st:
    st = st.replace("<w:pPrDefault/>", '<w:pPrDefault><w:pPr><w:bidi w:val="0"/></w:pPr></w:pPrDefault>')
write(st_p, st)

# 9. rezip
out = OUT
if os.path.exists(out):
    os.remove(out)
zf = zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED)
for root, _, files in os.walk(MS):
    for f in files:
        full = os.path.join(root, f)
        arc = os.path.relpath(full, MS)
        zf.write(full, arc)
zf.close()
print("wrote", out, os.path.getsize(out), "bytes")
