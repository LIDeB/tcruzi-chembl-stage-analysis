import sys
from pathlib import Path
import pandas as pd
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
RES=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
OUT=Path(sys.argv[2] if len(sys.argv)>2 else 'results/supplement/Supplementary_scaffold_analysis.docx')
OUT.parent.mkdir(parents=True,exist_ok=True)
_files={'Scaffold_diversity':'Table_S1_scaffold_diversity','Scaffold_overlap':'Table_S2_scaffold_overlap','Scaffold_cluster_bootstrap':'Table_S3_cluster_bootstrap','Shared_scaffold_stages':'Table_S4_shared_scaffolds','Paired_compounds':'Table_S5_paired_compounds'}
def T(n): return pd.read_csv(RES/'tables'/(_files[n]+'.csv')).values.tolist()
KN=pd.read_csv(RES/'tables'/'key_numbers.csv').set_index('key')['value']
FIG=RES/'figures'
AM,CI,EP='Amastigote (incl. trypomastigote in cells)','Circulating trypomastigote','Epimastigote'
core=[AM,CI,EP]
short={AM:'Amastigote*',CI:'Circulating trypomastigote',EP:'Epimastigote'}
from decimal import Decimal, ROUND_HALF_UP
def rh(x,d): return str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP))
def sig(x): return rh(x,1)
f1=lambda x:rh(x,1); i=lambda x:f"{int(round(float(x))):,}"
doc=Document()
s=doc.styles['Normal']; s.font.name='Arial'; s.font.size=Pt(9.5); s.element.rPr.rFonts.set(qn('w:eastAsia'),'Arial')
for sec in doc.sections: sec.left_margin=sec.right_margin=Inches(0.85); sec.top_margin=sec.bottom_margin=Inches(0.7)
def H(t,l=1):
    h=doc.add_heading(t,level=l)
    for r in h.runs: r.font.name='Arial'; r.font.color.rgb=RGBColor(0x1F,0x4E,0x79)
    return h
def P(t,italic=False,size=None,align=True):
    p=doc.add_paragraph(); parts=t.split('**')
    for k,x in enumerate(parts):
        r=p.add_run(x); r.bold=(k%2==1); r.italic=italic
        if size: r.font.size=Pt(size)
    if align: p.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after=Pt(4); return p
def shade(cell,fill):
    tcPr=cell._tc.get_or_add_tcPr(); sh=OxmlElement('w:shd'); sh.set(qn('w:val'),'clear'); sh.set(qn('w:color'),'auto'); sh.set(qn('w:fill'),fill); tcPr.append(sh)
def table(cap,head,rows,widths,note=None):
    c=doc.add_paragraph(); r=c.add_run(cap); r.bold=True; r.font.size=Pt(9); c.paragraph_format.keep_with_next=True; c.paragraph_format.space_after=Pt(3)
    t=doc.add_table(rows=1,cols=len(head)); t.style='Table Grid'; t.alignment=WD_TABLE_ALIGNMENT.CENTER; t.autofit=False
    for j,h in enumerate(head):
        cell=t.rows[0].cells[j]; cell.text=''; run=cell.paragraphs[0].add_run(h); run.bold=True; run.font.size=Pt(8); run.font.color.rgb=RGBColor(255,255,255); shade(cell,'1F4E79'); cell.paragraphs[0].alignment=WD_ALIGN_PARAGRAPH.CENTER
    for row in rows:
        cells=t.add_row().cells
        for j,v in enumerate(row):
            cells[j].text=''; run=cells[j].paragraphs[0].add_run(str(v)); run.font.size=Pt(8)
            cells[j].paragraphs[0].alignment=WD_ALIGN_PARAGRAPH.LEFT if j==0 else WD_ALIGN_PARAGRAPH.CENTER
    for row in t.rows:
        for j,w in enumerate(widths): row.cells[j].width=Inches(w)
    # repeat header
    trPr=t.rows[0]._tr.get_or_add_trPr(); th=OxmlElement('w:tblHeader'); th.set(qn('w:val'),'true'); trPr.append(th)
    if note:
        n=doc.add_paragraph(); r=n.add_run(note); r.font.size=Pt(8); r.italic=True
    else: doc.add_paragraph()
def fig(path,w,cap):
    doc.add_picture(str(path),width=Inches(w)); doc.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER; doc.paragraphs[-1].paragraph_format.keep_with_next=True
    p=doc.add_paragraph(); r=p.add_run(cap); r.font.size=Pt(8.5); r.italic=True; p.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY


t=doc.add_paragraph(); r=t.add_run('Supplementary Information: Scaffold analysis'); r.bold=True; r.font.size=Pt(14); r.font.color.rgb=RGBColor(0x1F,0x4E,0x79)
P(f'**Rationale and methods.** In the public data, each parasite stage was largely tested with different compounds, so differences in potency between stages could reflect the chemical series rather than stage biology. We therefore analysed the {i(KN['compound_stage_values'])} per-compound, per-stage values behind Figure 1 (ChEMBL 37, 17 November 2026; IC50 and EC50 pooled; pIC50/pEC50 = 9 − log10[nM]; replicates collapsed to the median; medians and interquartile ranges computed on the pIC50/pEC50 scale and back-transformed to µM). Structures were processed with RDKit: the largest fragment was kept and the Bemis–Murcko scaffold was computed (Bemis & Murcko, 1996); acyclic compounds and molecules with unparsable SMILES were treated as single-compound clusters. We quantified scaffold diversity (number of scaffolds, scaffolds per compound, effective number of scaffolds = 1/Σp²) and overlap between stages (Jaccard index), estimated 95% confidence intervals by a cluster bootstrap that resamples scaffolds rather than compounds (5,000 resamples; seed 20261117), and repeated the comparison (i) restricted to scaffolds present in all three stages, and (ii) for compounds measured in two stages (Spearman correlation; median ΔpAct = pAct[A] − pAct[B]; Wilcoxon signed-rank test). All steps are run by one deterministic script; script, raw data (SHA-256 recorded) and outputs are available at [DOI/URL].')
div=[r for r in T('Scaffold_diversity') if r[0] in core]
ov=T('Scaffold_overlap')
P(f'**Chemical diversity and overlap.** The chemistry tested on amastigotes was far more diverse ({i(div[0][4])} scaffolds; effective number {i(div[0][12])}) than that tested on circulating trypomastigotes ({i(div[1][4])}; {i(div[1][12])}) or epimastigotes ({i(div[2][4])}; {i(div[2][12])}) (Table S1, Figure S1). Overlap between stages was low (Jaccard indices {ov[0][5]:.2f}–{ov[2][5]:.2f}; Table S2): only {f1(ov[0][6])}% and {f1(ov[1][6])}% of amastigote compounds belong to scaffolds also tested in circulating trypomastigotes and epimastigotes, respectively, so unpaired comparisons mix stage and chemotype effects.')
table('Table S1. Scaffold diversity by stage.',['Stage','Compounds with rings','Murcko scaffolds','Scaffolds per compound','Singleton scaffolds (%)','Top-5 scaffolds (% compounds)','Effective no. of scaffolds'],
 [[short[r[0]],i(r[3]),i(r[4]),f"{r[6]:.2f}",f1(r[7]),f1(r[10]),i(r[12])] for r in div],[1.7,0.9,0.9,0.9,0.9,1.0,0.9],'*Includes trypomastigotes assayed in host cells.')
table('Table S2. Scaffolds shared between stages.',['Stage A','Stage B','Scaffolds A','Scaffolds B','Shared','Jaccard index','% compounds of A in shared','% compounds of B in shared'],
 [[short[r[0]],short[r[1]],i(r[2]),i(r[3]),i(r[4]),f"{r[5]:.3f}",f1(r[6]),f1(r[7])] for r in ov],[1.3,1.5,0.7,0.7,0.6,0.7,0.9,0.9])
fig(FIG/'FigureS1_scaffold_coverage.png',3.4,'Figure S1. Cumulative percentage of compounds covered by the n most frequent Murcko scaffolds in each stage.')
cb=[r for r in T('Scaffold_cluster_bootstrap') if r[0] in core]
sh=[r for r in T('Shared_scaffold_stages') if r[0].endswith('3 stages')]
pr=T('Paired_compounds')
P(f'**The amastigote advantage persists but is smaller with matched chemistry.** Cluster-bootstrap 95% confidence intervals of the median potency did not overlap between stages (Table S3), so the differences are not explained by scaffold sampling alone; the intervals do not account for dependence within laboratories or assay protocols and should be read as lower bounds of the uncertainty. However, restricted to the {sh[0][2]} scaffolds tested in all three stages (Table S4), the median was {sig(sh[0][5])} µM for amastigotes, {sig(sh[2][5])} µM for epimastigotes and {sig(sh[1][5])} µM for circulating trypomastigotes, i.e. amastigotes were {sh[2][5]/sh[0][5]:.1f}- and {sh[1][5]/sh[0][5]:.1f}-fold more potent than epimastigotes and circulating trypomastigotes, respectively, versus {cb[2][3]/cb[0][3]:.1f}- and {cb[1][3]/cb[0][3]:.1f}-fold in the unmatched comparison. Likewise, for the same compound the median potency difference between stages was only {min(10**abs(r[4]) for r in pr):.2f}- to {max(10**abs(r[4]) for r in pr):.2f}-fold (Table S5; n = {pr[0][2]}–{pr[1][2]} compounds per pair; Spearman ρ = {pr[2][3]:.2f}–{pr[1][3]:.2f}). Thus, amastigotes remained the most sensitive stage, but part of the apparent difference reflects the chemical series evaluated in each stage.')
table('Table S3. Potency by stage with cluster-bootstrap 95% CI (scaffolds resampled).',['Stage','Compounds','Clusters','Median, µM [95% CI]','% < 10 µM [95% CI]','% < 1 µM [95% CI]'],
 [[short[r[0]],i(r[1]),i(r[2]),f"{sig(r[3])} [{sig(r[4])}–{sig(r[5])}]",f"{f1(r[6])} [{f1(r[7])}–{f1(r[8])}]",f"{f1(r[9])} [{f1(r[10])}–{f1(r[11])}]"] for r in cb],[1.7,0.8,0.7,1.4,1.4,1.4])
table('Table S4. Potency restricted to scaffolds present in all three stages.',['Stage','Shared scaffolds','Compounds','Median, µM','IQR, µM','% < 10 µM','% < 1 µM'],
 [[short[r[1]],i(r[2]),i(r[3]),sig(r[5]),f"{sig(r[6])}–{sig(r[7])}",f1(r[8]),f1(r[9])] for r in sh],[1.7,0.9,0.9,0.9,1.1,0.9,0.9])
table('Table S5. Compounds measured in two stages.',['Stage A','Stage B','Compounds','Spearman ρ','Median ΔpAct (A − B)','Fold difference','Wilcoxon p'],
 [[short[r[0]],short[r[1]],i(r[2]),f"{r[3]:.2f}",f"{r[4]:+.2f}",f"{10**abs(r[4]):.2f}"+(' (B more potent)' if r[4]<0 else ''),('< 0.001' if r[5]<0.001 else f"{r[5]:.3f}")] for r in pr],[1.5,1.5,0.8,0.8,1.0,1.2,0.7],
 'ΔpAct > 0: more potent in stage A. Compounds measured in several stages are not a random sample and come from different assays.')
fig(FIG/'FigureS2_paired_amastigote_vs_circulating.png',3.3,'Figure S2. Compounds measured in both amastigote and circulating-trypomastigote assays (one value per compound and stage). Solid line: identity; grey band: ±1 log unit; dotted lines: 10 µM and 1 µM.')
P(f'**Limitations.** Parasite stage was inferred from free-text assay descriptions without manual audit; trypomastigotes used to infect host cells were assigned to the amastigote group when the read-out was intracellular; assays described as “infected in…” but read on free parasites (blood of infected mice, or ≤ 48 h assays counted directly by Neubauer chamber, haemocytometer, Pizzi-Brener, motility or lysis; {int(KN['reclassified_assays'])} assays, {i(KN['reclassified_measurements'])} measurements) were assigned to circulating trypomastigotes by a heuristic rule that has not been audited exhaustively. Assays differ in strain, host cell, exposure time, readout and laboratory (benznidazole potency in amastigote assays spans about {KN['benznidazole_amastigote_P90_over_P10']:.0f}-fold between the 10th and 90th percentiles), and one screening set contributes {KN['top_source_pct_of_amastigote_rows']:.0f}% of the amastigote measurements. Censored values were excluded, so the proportion of inactive compounds is underestimated.',size=9)
P('**References.** Bemis GW, Murcko MA. J Med Chem 1996;39:2887–2893. Efron B. Ann Stat 1979;7:1–26. RDKit: https://www.rdkit.org.',size=8.5)
doc.save(OUT)
