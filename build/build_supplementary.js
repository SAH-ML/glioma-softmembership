// Supplementary: tables only (S1-S3), each cited in the manuscript in order.
const fs=require('fs');const d=require('docx');
const {Document,Packer,Paragraph,TextRun,AlignmentType,LineRuleType,Table,TableRow,TableCell,WidthType,BorderStyle,ShadingType,Footer,PageNumber}=d;
const FONT="Palatino Linotype",BODY=20,SMALL=18,G="D9D9D9";
function R(t,o={}){return new TextRun({text:t,font:FONT,size:o.size||BODY,bold:o.bold,italics:o.italics});}
function cap(n,t){return new Paragraph({style:"MDPI41tablecaption",indent:{left:0},spacing:{before:160,after:60},children:[R(n+" ",{bold:true,size:SMALL}),R(t,{size:SMALL})]});}
function cell(txt,{w,bold,fill,align}={}){return new TableCell({width:{size:w,type:WidthType.DXA},shading:fill?{type:ShadingType.CLEAR,fill:fill,color:"auto"}:undefined,margins:{top:40,bottom:40,left:80,right:80},children:[new Paragraph({style:"MDPI42tablebody",alignment:align||AlignmentType.LEFT,spacing:{after:0,line:240,lineRule:LineRuleType.AUTO},children:[R(txt,{size:SMALL,bold:bold})]})]});}
function T(widths,header,rows){const bd={style:BorderStyle.SINGLE,size:4,color:"000000"};const borders={top:bd,bottom:bd,left:bd,right:bd,insideHorizontal:bd,insideVertical:bd};
  const hr=new TableRow({tableHeader:true,children:header.map((t,i)=>cell(t,{w:widths[i],bold:true,fill:G,align:i===0?AlignmentType.LEFT:AlignmentType.CENTER}))});
  const trs=rows.map(r=>new TableRow({children:r.map((t,i)=>cell(t,{w:widths[i],align:i===0?AlignmentType.LEFT:AlignmentType.CENTER}))}));
  return new Table({columnWidths:widths,width:{size:widths.reduce((a,b)=>a+b,0),type:WidthType.DXA},borders,rows:[hr,...trs]});}
function spacer(){return new Paragraph({spacing:{after:60},children:[R("",{size:SMALL})]});}

const C=[];
C.push(new Paragraph({style:"MDPI21heading1",indent:{left:0},spacing:{after:60},children:[R("Supplementary Materials",{size:30,bold:true})]}));
C.push(new Paragraph({style:"MDPI16affiliation",indent:{left:0},spacing:{after:200},children:[R("Interpretable Machine Learning for Glioma Prognostication: A Fuzzy Soft-Membership Transcriptomic Grade Adds Value Beyond Histological Grade and IDH. Asif Hassan Syed, Ahmad AbdulQadir AlRababah, Altyeb Altaher Taha, Abubakar Elsafi, Ahmed Hamza Osman, Yakubu Suleiman Baguda and Hani Moaiteq Aljahdali.",{italics:true,size:SMALL})]}));

C.push(cap("Table S1.","Held-out concordance index (mean (standard deviation)) for the nested glioma Cox models across fifty held-out folds (five folds repeated ten times), in the TCGA discovery cohort and the CGGA external cohort. The held-out Spearman correlation between the soft-membership score and ordinal grade in TCGA was 0.680 (0.001)."));
C.push(T([4360,2500,2500],
  ["Survival model","TCGA","CGGA"],
  [["Age","0.788 (0.000)","0.644 (0.001)"],
   ["Age + grade","0.838 (0.000)","0.740 (0.003)"],
   ["Age + score","0.851 (0.001)","0.744 (0.001)"],
   ["Age + grade + score","0.853 (0.000)","0.764 (0.001)"],
   ["Age + grade + IDH","0.856 (0.000)","0.774 (0.003)"],
   ["Age + grade + IDH + score","0.861 (0.001)","0.782 (0.001)"]]));
C.push(spacer());

C.push(cap("Table S2.","Colorectal negative control: held-out concordance index (mean (standard deviation)) of stage-based Cox models with and without consensus molecular subtype (CMS) memberships and membership entropy."));
C.push(T([4360,2500,2500],
  ["Survival model","TCGA colorectal","GSE39582"],
  [["Stage","0.681 (0.006)","0.595 (0.001)"],
   ["Stage + CMS","0.688 (0.002)","0.618 (0.001)"],
   ["Stage + entropy","0.675 (0.006)","0.590 (0.008)"],
   ["Stage + CMS + entropy","0.686 (0.002)","0.617 (0.003)"]]));
C.push(spacer());

C.push(cap("Table S3.","The 25 genes with the highest absolute Spearman correlation with ordinal grade in the TCGA discovery cohort, which dominate the transferred soft-membership score. Genes are given by Entrez Gene identifier (symbols resolvable through NCBI Gene)."));
const top=["121457","9232","55010","1017","6790","2653","3838","1058","891","55723","55143","871","492311","7171","81567","2882","7465","55165","146691","112597","91687","55635","10112","3485","890"];
const rowsS3=[];
for(let i=0;i<top.length;i+=5){
  rowsS3.push([String(i+1)+"–"+String(Math.min(i+5,top.length)), top.slice(i,i+5).join(",  ")]);
}
C.push(T([1800,7560],["Rank","Entrez Gene IDs"],rowsS3));
C.push(spacer());

// --- Software, code and data availability (MDPI research-data policy) ---
function noteHead(t){return new Paragraph({style:"MDPI21heading1",indent:{left:0},spacing:{before:200,after:60},children:[R(t,{size:22,bold:true})]});}
function noteBody(children){return new Paragraph({style:"MDPI42tablebody",indent:{left:0},alignment:AlignmentType.JUSTIFIED,spacing:{after:60,line:252,lineRule:LineRuleType.AUTO},children});}
C.push(noteHead("Software and Code"));
C.push(noteBody([R("All analyses were carried out in Python 3 with the following open-source packages (minimum versions, as pinned in the project requirements file): NumPy (≥1.23), pandas (≥1.5), SciPy (≥1.9), scikit-learn (≥1.2), scikit-fuzzy (≥0.4), lifelines (≥0.27) and Matplotlib (≥3.6). The complete analysis code and the processed data needed to reproduce every table and figure are openly available at ",{size:SMALL}),R("https://github.com/SAH-ML",{size:SMALL}),R(".",{size:SMALL})]));
C.push(noteHead("Data Availability"));
C.push(noteBody([R("All primary datasets are publicly available: TCGA diffuse glioma and colorectal data (through the TCGA project and cBioPortal), CGGA data (CGGA portal), and GSE16011, GSE108474 (REMBRANDT), GSE39582, GSE47552, GSE6477 and GSE5900 (NCBI Gene Expression Omnibus). The processed data underlying Tables S1–S3 are contained within this supplementary material and the associated code repository.",{size:SMALL})]));

const doc=new Document({creator:"Asif Hassan Syed",title:"Supplementary Materials",styles:{default:{document:{run:{font:FONT,size:BODY}}}},
  sections:[{properties:{page:{size:{width:11906,height:16838},margin:{top:1417,bottom:907,left:720,right:720,header:720,footer:612}}},
    children:C}]});
Packer.toBuffer(doc).then(b=>{fs.writeFileSync("/home/claude/supplementary.docx",b);console.log("written",b.length);});
