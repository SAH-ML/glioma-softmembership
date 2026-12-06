const fs=require('fs');
const d=require('docx');
const {Document,Packer,Paragraph,TextRun,AlignmentType,LineRuleType}=d;
const FONT="Palatino Linotype";
const SZ=22; // 11pt
function P(text,o={}){return new Paragraph({alignment:o.align||AlignmentType.JUSTIFIED,spacing:{after:o.after==null?150:o.after,line:252,lineRule:LineRuleType.AUTO},children:(Array.isArray(text)?text:[new TextRun({text,font:FONT,size:SZ,bold:o.bold})])});}
function R(t,o={}){return new TextRun({text:t,font:FONT,size:SZ,bold:o.bold,italics:o.i});}

const C=[];
C.push(P("7 December 2026",{align:AlignmentType.LEFT,after:240}));
C.push(P("To the Editor-in-Chief",{align:AlignmentType.LEFT,after:0}));
C.push(P("Machine Learning and Knowledge Extraction (MAKE)",{align:AlignmentType.LEFT,after:240}));
C.push(P("Dear Editor,",{align:AlignmentType.LEFT,after:200}));

C.push(P([R("We are pleased to submit our original research manuscript, "),R("“Interpretable Machine Learning for Glioma Prognostication: A Fuzzy Soft-Membership Transcriptomic Grade Adds Value Beyond Histological Grade and IDH”",{i:true}),R(", for consideration in Machine Learning and Knowledge Extraction. The study develops an interpretable machine-learning method that extracts a continuous, clinically meaningful grade from high-dimensional tumour gene expression, which places it within the journal's core scope of machine learning and knowledge extraction.")]));

C.push(P("Histological grade and IDH status are central to glioma prognostication, but both are categorical, and tumours of the same grade often follow different clinical courses. We asked whether a continuous, transcriptome-derived grade could add prognostic information beyond these established markers. We developed a fuzzy soft-membership model that turns tumour gene expression into a single continuous grade score. The model is leak-free by design: per-gene standardisation, supervised gene selection and the grade prototypes were all fitted on training folds only, and each tumour then received a fuzzy c-means membership across the ordered grade prototypes, which was summed into an expected grade. In nested Cox survival models, the continuous score improved held-out discrimination beyond age and histological grade, with the concordance index rising from 0.838 to 0.853 in the TCGA discovery cohort, and a smaller further gain once IDH status was present (0.856 to 0.861). The improvement held in an independent CGGA cohort, from 0.740 to 0.764 over age and grade, and from 0.774 to 0.782 with IDH. These gains are real and externally validated, and they are modest, which we report plainly."));

C.push(P("Two controls define where the method applies. A colorectal cancer analysis, in which the molecular subtypes are discrete rather than ordered, showed no benefit, and a myeloma analysis recovered a known ordered progression axis. The score is interpretable by construction, as a bounded weighted average over an ordered gene axis, so it needs no post-hoc surrogate model."));

C.push(P([R("We believe the work is a close fit for Machine Learning and Knowledge Extraction, as it speaks directly to several themes within the journal's scope: supervised "),R("feature selection"),R(" on high-dimensional expression data, a fuzzy soft-membership representation of "),R("uncertainty"),R(", cross-platform "),R("transfer learning"),R(" together with an explicit account of when it succeeds and fails, and "),R("interpretability"),R(" obtained by construction rather than through a post-hoc explainer. In keeping with the journal's emphasis on full, reproducible reporting, we describe the complete leak-free protocol in detail and make the analysis code and processed data openly available, so that every reported result can be reproduced.")]));

C.push(P("This manuscript is original, has not been published previously, and is not under consideration by any other journal. All authors have read and approved the submission and declare no conflict of interest. The data used are from public repositories and the analysis code is openly available, as stated in the manuscript."));

C.push(P("We thank you for considering our work and look forward to your response.",{after:240}));

C.push(P("Yours sincerely,",{align:AlignmentType.LEFT,after:240}));
C.push(P([R("Asif Hassan Syed and Altyeb Altaher Taha",{bold:true})],{align:AlignmentType.LEFT,after:0}));
C.push(P("Faculty of Computing and Information Technology in Rabigh, King Abdulaziz University, Jeddah 21911, Saudi Arabia",{align:AlignmentType.LEFT,after:0}));
C.push(P("shassan1@kau.edu.sa; aaataha@kau.edu.sa",{align:AlignmentType.LEFT,after:0}));

const doc=new Document({styles:{default:{document:{run:{font:FONT,size:SZ}}}},sections:[{properties:{page:{size:{width:12240,height:15840},margin:{top:1080,bottom:1080,left:1440,right:1440}}},children:C}]});
Packer.toBuffer(doc).then(b=>{fs.writeFileSync("cover_letter.docx",b);console.log("written cover_letter.docx",b.length);});
