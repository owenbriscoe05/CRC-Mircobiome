"""Rebuild the eight-slide PI briefing from this analysis snapshot."""
import csv
import sys
from pathlib import Path
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET
from zipfile import ZipFile, ZIP_DEFLATED
from PIL import Image, ImageDraw, ImageFont

results = Path(sys.argv[1])
root = Path(__file__).resolve().parents[2]
template = root / 'CRC_three_cohort_summary.pptx'
destination = results / "CRC_continuous_associations.pptx"
def records(path):
    with (results/path).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
summary = {r['dataset']:r for r in records("overview.tsv")}
validation = {r['dataset']:r for r in records('validation/summary.tsv')}['AC_ICAM_16S']
# Prevent the narrative from being reused silently on an updated cohort release.
assert [int(validation[k]) for k in ('discoveries','tested','supported','opposite_significant','both_screens')]==[1019,525,12,23,2]
assert [int(summary[k]['hits']) for k in ['TCGA','AC_ICAM_16S','AC_ICAM_WGS']]==[1019,5007,9222]
ink='153043'
teal='006D65'
orange='B0472A'
slate='435F70'
pale='E9F3F1'
line='CEDBDD'
white='FFFFFF'
font_dir=Path('/System/Library/Fonts/Supplemental')
A="http://schemas.openxmlformats.org/drawingml/2006/main"
P="http://schemas.openxmlformats.org/presentationml/2006/main"
R="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG="http://schemas.openxmlformats.org/package/2006/relationships"
def pos(v): return round(v*12700)
def bounds(x,y,w,h):
    assert min(x,y)>=0 and x+w<=960.01 and y+h<=540.01
    return f'<a:xfrm><a:off x="{pos(x)}" y="{pos(y)}"/><a:ext cx="{pos(w)}" cy="{pos(h)}"/></a:xfrm>'
def fill(c): return f'<a:solidFill><a:srgbClr val="{c}"/></a:solidFill>'
def font(size,bold=False):
    return ImageFont.truetype(str(font_dir/('Arial Bold.ttf' if bold else 'Arial.ttf')),round(size*2))
slides=[]
class Slide:
    def __init__(self,section,title):
        self.shapes=[]
        self.media=[]
        self.img=Image.new("RGB",(1920,1080),"white")
        self.draw=ImageDraw.Draw(self.img)
        slides.append(self)
        self.text(40,20,800,section.upper(),12,teal,True)
        self.text(882,20,42,f"{len(slides):02} / 08",11,slate)
        self.text(39,46,890,title,29,ink,True)
        self.box(40,91,880,1.2,line)
    def box(self,x,y,w,h,c):
        i=len(self.shapes)+2
        self.shapes.append(f'<p:sp><p:nvSpPr><p:cNvPr id="{i}" name="Rule {i}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr>{bounds(x,y,w,h)}<a:prstGeom prst="rect"><a:avLst/></a:prstGeom>{fill(c)}<a:ln><a:noFill/></a:ln></p:spPr></p:sp>')
        self.draw.rectangle((2*x,2*y,2*(x+w),2*(y+h)),fill='#'+c)
    def text(self,x,y,w,txt,size=17,color=ink,bold=False):
        face=font(size,bold)
        words=txt.split()
        if not words: return
        lines=['']
        for word in words:
            s=(lines[-1]+' '+word).strip()
            if face.getlength(s)/2>w-3:
                if not lines[-1]: raise ValueError(word)
                lines.append(word)
            else: lines[-1]=s
        if size>=28 and len(lines)>1: raise ValueError(txt)
        for k,s in enumerate(lines):
            top=y+k*size*1.25
            i=len(self.shapes)+2
            self.shapes.append(f'''<p:sp><p:nvSpPr><p:cNvPr id="{i}" name="{escape(s[:45])}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr><p:spPr>{bounds(x,top,w,1.31*size)}<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/><a:ln><a:noFill/></a:ln></p:spPr><p:txBody><a:bodyPr wrap="none" lIns="0" rIns="0" tIns="0" bIns="0" anchor="t"><a:noAutofit/></a:bodyPr><a:lstStyle/><a:p><a:pPr><a:buNone/></a:pPr><a:r><a:rPr lang="en-US" sz="{round(size*100)}" b="{int(bold)}">{fill(color)}<a:latin typeface="Arial"/></a:rPr><a:t>{escape(s)}</a:t></a:r></a:p></p:txBody></p:sp>''')
            self.draw.text((2*x,2*top+size*.18),s,font=face,fill='#'+color)
        return y+len(lines)*size*1.25
    def plot(self,file,x,y,w,h):
        path=results/'figures'/(file+'.png')
        picture=Image.open(path).convert('RGB')
        scale=min(w/picture.width,h/picture.height)
        ww,hh=picture.width*scale,picture.height*scale
        x+=(w-ww)/2
        y+=(h-hh)/2
        i=len(self.shapes)+2
        self.media.append(path)
        self.shapes.append(f'<p:pic><p:nvPicPr><p:cNvPr id="{i}" name="{file}"/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr><p:blipFill><a:blip r:embed="rId{1+len(self.media)}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill><p:spPr>{bounds(x,y,ww,hh)}<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>')
        self.img.paste(picture.resize((round(ww*2),round(hh*2)),Image.Resampling.LANCZOS),(round(2*x),round(2*y)))
    def foot(self,note):
        self.box(40,482,880,.8,line)
        bottom=self.text(40,493,880,note,12.5,slate)
        assert bottom<530
    def table(self,x,y,widths,rows,step=36,size=15):
        for j,row in enumerate(rows):
            yy=y+j*step
            if not j or j%2==0: self.box(x,yy,sum(widths),step,ink if not j else pale)
            left=x
            for k,(value,w) in enumerate(zip(row,widths)):
                bottom=self.text(left+8,yy+(step-size*1.2)/2,w-12,value,size,white if not j else ink,k==0 or not j)
                assert bottom<=yy+step+1,(value,bottom,yy+step)
                left+=w
    def xml(self):
        return f'''<p:sld xmlns:p="{P}" xmlns:a="{A}" xmlns:r="{R}"><p:cSld><p:bg><p:bgPr>{fill(white)}<a:effectLst/></p:bgPr></p:bg><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>{''.join(self.shapes)}</p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>'''
    def rels(self):
        images=''.join(f'<Relationship Id="rId{i}" Type="{R}/image" Target="../media/{f.name}"/>' for i,f in enumerate(self.media,2))
        return f'<Relationships xmlns="{PKG}"><Relationship Id="rId1" Type="{R}/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>{images}</Relationships>'

s=Slide("Colorectal cancer   /   Owen Briscoe   /   Yang Lab","12 of 525 testable associations recurred in AC-ICAM")
s.plot("discovery_validation",32,111,552,350)
s.text(610,112,308,"TCGA discovery",19,teal,True)
s.text(610,145,310,"Screening 53 bacterial genera against 18,837 genes identified 1,019 associations. AC-ICAM 16S covered 525 of those pairs.",17)
s.text(610,266,310,"35 passed follow-up testing",19,ink,True)
s.text(610,305,308,"12 had the same direction.",18,teal,True)
s.text(610,340,308,"23 reversed direction.",18,orange,True)
s.text(610,390,308,"Across both full screens, two pairs agreed in direction and 16 reversed.",16,slate)
s.foot("Each dot represents one gene–genus pair. Discovery used a 5% false discovery rate (FDR) across all TCGA pairs. Follow-up used a separate 5% FDR across the 525 testable pairs in AC-ICAM 16S.")
s=Slide("Analysis design","The expanded screen uses each tumor’s abundance")
s.text(40,110,877,"Spearman correlation measures whether a gene’s expression tends to rise or fall as a genus becomes more abundant. Tumors in the middle third now contribute to the estimate.",17)
table=[["Dataset","Tumors","Genera","Genes","Pairs tested","FDR < 5%"]]
labels=["TCGA","AC-ICAM 16S","AC-ICAM WGS","Matched 16S","GSE95132","GSE104836","GSE137327","GSE50760"]
for label,r in zip(labels,summary.values()):
    table.append([label]+[f"{int(r[k]):,}" for k in ("n","genera","genes","pairs","hits")])
s.table(40,170,[200,110,110,125,185,150],table,29,14.5)
s.text(40,444,878,"13 of 377 TCGA profiles had zero abundance across all genera and were excluded.",15,orange,True)
s.foot("Genera required detection in at least 20% of tumors and at least three tumors. Genes required positive values in at least 10%. Both needed four distinct values. Each row has its own FDR correction. GEO used exact permutation tests.")
s=Slide("Cross-cohort results","Two pairs passed both screens in the same direction")
s.plot("leading_pairs",28,108,548,361)
s.text(597,117,325,"Parabacteroides and WNT2B",18,teal,True)
s.text(597,149,320,"Higher abundance tracked higher expression. Full-screen q values were 0.049 in TCGA and 0.041 in AC-ICAM 16S.",16)
s.text(597,250,325,"Hungatella and AIFM3",18,teal,True)
s.text(597,282,320,"Higher abundance tracked lower expression. Full-screen q values were 0.036 and 0.049, respectively.",16)
s.text(597,378,320,"Both kept their direction in the log-ratio check. TCGA q values rose to 0.229 and 0.094.",15.5,orange,True)
s.foot("Each dot is a tumor. Ties share a percentile, including zeros. Lines summarize trends in the ranks. The log-ratio check expresses each genus relative to the geometric mean of the eligible genera in that cohort.")
s=Slide("Comparison with the original analysis","Continuous testing changed which genes stood out")
s.plot("method_comparison",30,113,610,330)
s.text(653,121,265,"TCGA",19,teal,True)
s.text(653,155,267,"For Faecalibacterium, 310 genes passed the high–low test and 174 passed the continuous test. The two lists shared 169 genes.",16)
s.text(653,288,265,"AC-ICAM 16S",19,teal,True)
s.text(653,321,267,"For the same genus, the count rose from 186 to 446. The two lists shared 182 genes.",16)
s.foot("Both methods used the same eligible tumors and genes, correcting across genes per genus. The original TCGA result of 376 used all 377 profiles and 20,530 genes. The paired comparison uses 364 tumors and 18,837 genes.")
s=Slide("Original candidate genes","The IL6 association still changes direction")
s.text(40,109,882,"Higher Faecalibacterium abundance tracked lower IL6 expression in AC-ICAM. The weak positive association in TCGA fell short of the full-screen threshold.",17)
s.plot("IL6_Faecalibacterium",33,174,894,260)
s.text(94,440,243,"Screen q = 0.320",16,slate,True)
s.text(389,440,245,"Screen q = 0.00015",16,teal,True)
s.text(693,440,224,"Screen q = 0.025",16,teal,True)
s.foot("Each dot is a tumor. Lines summarize trends in the ranks. The TCGA correlation was +0.144 with the 13 empty profiles included and +0.122 after their exclusion. Both AC-ICAM assays use overlapping patients.")
s=Slide("Assay sensitivity","The three original genera ranked similarly across assays")
s.plot("matched_assays",25,112,520,345)
s.text(563,114,353,"Same 167 tumors, two assays",19,teal,True)
s.text(563,153,355,"Across 25 shared genera, the median correlation between 16S and WGS abundance was 0.64.",16)
s.table(565,247,[211,140],[["Genus","Abundance ρ"],["Bacteroides","0.812"],["Faecalibacterium","0.828"],["Fusobacterium","0.833"]],33,15)
s.text(565,402,353,"For Faecalibacterium and IL6, matched 16S gave ρ = −0.422 and WGS gave ρ = −0.285.",15.5)
s.foot("Each point represents a genus. The horizontal axis compares abundance across the same tumors. The vertical axis compares the two sets of gene correlations. Teal marks the original three genera.")
s=Slide("Aim 1 and sensitivity analyses","The original candidate panel gives a narrower view")
s.text(40,110,873,"Of the 45 Aim 1 candidates, 41 genes passed filtering in TCGA and 39 in AC-ICAM. The focused test covered these genes and the three original genera.",17)
s.table(40,181,[195,145,176,175,189],[["Dataset","Tests","Fusobacterium","Bacteroides","Faecalibacterium"],["TCGA","123","0","0","9"],["AC-ICAM 16S","117","5","0","6"]],38,15)
s.text(40,326,415,"Adjustment narrowed the list",18,teal,True)
s.text(40,362,411,"Of the 12 same-direction follow-up pairs, three also passed the adjusted 16S follow-up test. These involved WNT2B, AIFM3 and RTN2.",16)
s.text(492,326,422,"GEO remains exploratory",18,teal,True)
s.text(492,362,422,"Three Bacteroides pairs passed the focused test in GSE137327, which had nine tumors. No GEO study confirmed a TCGA discovery after correction.",16)
s.foot("The table counts significant pairs after correction across the original genera and eligible drivers together. The adjusted 16S follow-up included tumor location, microsatellite instability, age and sex across 525 testable pairs.")
s=Slide("Interpretation and next steps","What to carry forward into network analysis")
s.text(40,109,877,"The two leading pairs are candidates for follow-up. Their sensitivity to how relative abundance is expressed makes independent validation a priority.",18)
for y,title,body in [
(184,"Check the leading pairs","Test Parabacteroides–WNT2B and Hungatella–AIFM3 in a cohort with matched tumor RNA and bacterial profiles. AC-ICAM WGS lacked a Hungatella profile."),
(285,"Build separate networks","Use the matched TCGA matrices to build bacterial and host gene networks with MEGENA. Check that the bacterial modules persist under alternative ways of handling zeros."),
(386,"Test module associations","Correlate bacterial and gene module scores across tumors. Correct for the number of module pairs, then test the selected associations in AC-ICAM 16S.")]:
    s.box(40,y-7,880,1,line)
    s.text(40,y+8,268,title,17.5,teal,True)
    s.text(318,y+7,598,body,16)
s.foot("Data sources include TCGA / TCMA, AC-ICAM (Roelands et al., 2023) and four GEO studies. The analysis estimates associations in bulk tumor tissue. Cellular composition and technical differences may influence the results.")

with ZipFile(template) as source, ZipFile(destination,'w',ZIP_DEFLATED) as output:
    for name in source.namelist():
        if name.startswith("ppt/slides/") or name.startswith("docProps/"): continue
        output.writestr(name,source.read(name))
    output.writestr("docProps/core.xml",'<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/"><dc:title>Continuous host–microbiome associations in colorectal cancer</dc:title><dc:creator>Owen Briscoe</dc:creator></cp:coreProperties>')
    output.writestr("docProps/app.xml",'<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"><Slides>8</Slides></Properties>')
    for j,slide in enumerate(slides,1):
        output.writestr(f"ppt/slides/slide{j}.xml",slide.xml())
        output.writestr(f"ppt/slides/_rels/slide{j}.xml.rels",slide.rels())
        for file in slide.media: output.write(file,"ppt/media/"+file.name)
with ZipFile(destination) as ppt:
    import posixpath
    for name in ppt.namelist():
        if name.endswith((".xml",".rels")):
            node=ET.fromstring(ppt.read(name))
            if name.endswith(".rels"):
                for rel in node:
                    part=posixpath.normpath(posixpath.join(posixpath.dirname(posixpath.dirname(name)),rel.get("Target")))
                    assert part in ppt.namelist(),part
preview=Image.new("RGB",(1440,4*413),"#C9D7DA")
for i,slide in enumerate(slides):
    preview.paste(slide.img.resize((712,401)),(i%2*720,i//2*413))
preview.save(results/"work"/"deck_preview.jpg",quality=94)
