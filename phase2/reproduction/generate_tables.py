"""Generate editable tables/captions and copy frozen numerical source data.
Usage: python generate_tables.py STEP08A_REVIEW_ZIP OUTPUT_DIRECTORY
Requires python-docx, pandas and dependencies of generate_figures.py.
"""
import argparse, csv
from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from generate_figures import open_data, table, ag
import pandas as pd

def write_csv(out,name,head,rows):
    with (out/'Tables'/name).open('w',newline='',encoding='utf-8-sig') as f:
        csv.writer(f).writerows([head,*rows])
def fmt(n):return f'{int(n):,}'
def dec(n):return f'{float(n):.3f}'
def doc(out,z):
    d=Document();sec=d.sections[0];sec.page_width=Inches(8.27);sec.page_height=Inches(11.69)
    sec.top_margin=Inches(.65);sec.bottom_margin=Inches(.65);sec.left_margin=Inches(.73);sec.right_margin=Inches(.73)
    sec.header_distance=Inches(.28);sec.footer_distance=Inches(.28)
    normal=d.styles['Normal'];normal.font.name='Arial';normal.font.size=Pt(10.5);normal.paragraph_format.space_after=Pt(6)
    normal.paragraph_format.line_spacing=1.08
    for name in ['Title','Heading 1','Heading 2']:
        st=d.styles[name];st.font.name='Arial';st.font.color.rgb=RGBColor.from_string('1E3445')
    d.styles['Title'].font.size=Pt(20);d.styles['Heading 1'].font.size=Pt(15);d.styles['Heading 2'].font.size=Pt(12)
    header=sec.header.paragraphs[0];header.text='MLCLA-Net  |  Phase 2  •  Step 08B';header.runs[0].font.size=Pt(8);header.runs[0].font.color.rgb=RGBColor.from_string('61717B')
    footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    r=footer.add_run('Author review  |  ');r.font.size=Pt(8);r.font.color.rgb=RGBColor.from_string('61717B')
    field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
    def title(t):d.add_heading(t,level=1)
    def note(s):p=d.add_paragraph(s);p.paragraph_format.space_after=Pt(8);p.runs[0].font.size=Pt(9);p.runs[0].font.color.rgb=RGBColor.from_string('42525E')
    def cap(t,s):
        p=d.add_paragraph();p.add_run(t+' ').bold=True;p.add_run(s);p.paragraph_format.space_after=Pt(9)
    def tbl(name,heading,head,rows,widths):
        d.add_heading(heading,level=2)
        t=d.add_table(rows=1,cols=len(head));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False;t.style='Table Grid'
        for c,w in zip(t.columns,widths):c.width=Inches(w)
        for i,row in enumerate([head,*rows]):
            cells=t.rows[0].cells if i==0 else t.add_row().cells
            for j,(cell,v,w) in enumerate(zip(cells,row,widths)):
                cell.width=Inches(w);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(3);p.paragraph_format.space_before=Pt(3);p.paragraph_format.line_spacing=1.02
                if j>=2:p.alignment=WD_ALIGN_PARAGRAPH.CENTER
                r=p.add_run(str(v));r.font.name='Arial';r.font.size=Pt(9);r.bold=(i==0)
                tcPr=cell._tc.get_or_add_tcPr()
                if i==0 or i%2==0:
                    shd=OxmlElement('w:shd');shd.set(qn('w:fill'),'DDE9EF' if i==0 else 'F5F7F8');tcPr.append(shd)
            trPr=t.rows[i]._tr.get_or_add_trPr();trPr.append(OxmlElement('w:cantSplit'))
            if i==0:trPr.append(OxmlElement('w:tblHeader'))
        write_csv(out,name,head,rows)
    d.add_heading('Main tables',0)
    note('Proposed manuscript numbering. Values are drawn from the frozen Step 08A package; displayed precision is rounded only for readability. Full-precision data are supplied separately.')
    prep=ag(z,'Step04F_expression_preprocessing_summary').set_index('dataset')
    cohorts=ag(z,'Step07C_cohort_qc').set_index('cohort')
    rows=[]
    for acc,key,dis,role in [('GSE38974','COPD_mRNA','COPD','Discovery'),('TCGA-LUAD','LUAD_mRNA','LUAD','Discovery'),('GSE76925','GSE76925','COPD','Edge selection'),('GSE57148','GSE57148','COPD','Edge selection'),('GSE32863','GSE32863','LUAD','Edge selection')]:
        r=prep.loc[key];rows.append([acc,dis,role,fmt(r.primary_samples),fmt(r.other_samples),fmt(r.primary_eligible)])
    for acc,dis in [('GSE103174','COPD'),('GSE31210','LUAD')]:
        r=cohorts.loc[acc];rows.append([acc,dis,'Held-out module validation',fmt(r.disease_subjects),fmt(r.arrays-r.disease_subjects),f'{fmt(r.eligible_background)} / 1,596'])
    tbl('Table_01_Cohort_Roles.csv','Table 1. Cohort roles and expression eligibility',['Cohort','Disease','Role','Disease n','Other n','Eligible genes'],rows,[1.15,.63,1.72,.70,.70,1.35])
    note('Discovery and edge-selection eligibility counts refer to the full prepared expression matrix; held-out counts refer only to the 1,596 shared-gene background. Other arrays were not included in disease-only network reconstruction. TCGA-LUAD uses the 117 verified historical primary tumors, not the expanded cohort. GSE32863 contains 57 reconciled tumor–normal pairs; only tumors were used for edge selection.')
    g=ag(z,'Step06A_graph_summary')
    rows=[[r.graph.replace('_',' '),f'{r.stability_count_min}/20',fmt(r.copd_nodes),fmt(r.luad_nodes),fmt(r.copd_edges),fmt(r.luad_edges),fmt(r.identity_links),fmt(r.exact_shared_gene_pairs)] for r in g.itertuples()]
    tbl('Table_02_Network_Variants.csv','Table 2. Evidence-supported network variants',['Graph','Stability','COPD genes','LUAD genes','COPD edges','LUAD edges','Identity links','Shared pairs'],rows,[.94,.69,.85,.85,.85,.85,.85,.85])
    note('Positive 60 is the primary backbone; positive 80 is a nested sensitivity. Negative association graphs are diagnostic only. Identity links connect genuine shared HGNC genes; shared pairs are exact intralayer edge overlaps. Positive 60 has 7,581 distinct genes and conditional edge Jaccard 0.03827.')
    d.add_page_break();title('Calibrated modules and validation')
    s=table(z,'module_evidence_summary.csv')
    rows=[[f'M{r.community}',r.core_size,dec(r.shared_identity_jaccard),f'{r.primary_max_null_p:.3f}',f'{r.component_degree_max_null_p:.3f}',dec(r.seed11_core_jaccard)+' / '+dec(r.seed0_core_jaccard),r.BY_pathways] for r in s.itertuples()]
    tbl('Table_03_Calibrated_Modules.csv','Table 3. Strict shared module cores',['Module','Core genes','Identity Jaccard','Degree p','Refined p','Core Jaccard\nSeeds 11 / 0','BY terms'],rows,[.63,.69,.95,.8,.8,1.4,.75])
    note('Primary and refined p-values are max-null adjusted module-level tests (499 random correspondence refits each). Seed recurrence compares core memberships against seed 42. The four disjoint cores contain 194 genes; 18 terms passed BY across 1,212 pathway tests.')
    rows=[]
    for r in s.itertuples():
        for dis,acc in [('COPD','GSE103174'),('LUAD','GSE31210')]:
            get=lambda k:getattr(r,dis+'_'+k)
            rows.append([f'M{r.community}',dis,f'{get("covered")}/{r.core_size}',dec(get('primary_rho')),dec(get('adjusted_rho')),dec(get('non_disease_rho')),f'{dec(get("equal_n_disease_median"))}\n[{dec(get("equal_n_disease_q025"))}, {dec(get("equal_n_disease_q975"))}]'])
    tbl('Table_04_Heldout_Coherence.csv','Table 4. Held-out expression coherence',['Module','Cohort','Covered genes','Disease ρ','Adjusted ρ','Other ρ','Equal-n disease\nmedian [2.5–97.5%]'],rows,[.62,.73,.85,.85,.85,.85,1.85])
    note('COPD: GSE103174 (37 cases, 16 non-COPD arrays); LUAD: GSE31210 (226 tumors, 20 normal arrays). Disease ρ is mean signed Spearman correlation; adjusted ρ is mean signed residual rank correlation. All four cores passed cross-cohort conjunction Holm p = 0.0004 for unadjusted and adjusted disease coherence. All non-disease comparator conjunctions also passed at p = 0.0004. Equal-n estimates summarize 999 disease subsamples; quantiles are descriptive, not confidence intervals or group-difference tests.')
    d.add_page_break();title('Main figure captions')
    cap('Figure 1. Revised evidence-calibrated workflow.','mRNA expression matrices were harmonized by canonical HGNC identity and disease-only associations were reconstructed. Stable positive associations were selected using external disease cohorts. A two-layer weighted graph was fitted with independent baseline and joint optimization procedures, then assessed by conditional correspondence-null refitting. Four strict shared cores were frozen, annotated and validated in two held-out expression cohorts. The original three-layer graph and adaptive policy were retained as historical diagnostics, not as evidence of superiority.')
    cap('Figure 2. Association filtering and coupling sensitivity.','(A) Positive mRNA candidate counts, discovery reselection at ≥12 of 20 subsamples, and independently supported backbone edges (BY-adjusted replication). (B) Genuine COPD-only, shared and LUAD-only HGNC membership in the primary graph; exact edge conservation is assessed only among shared-gene endpoints. (C–D) Mean within-layer modularity and fraction of aligned identities for greedy fits initialized by matched independent Leiden partitions across coupling λ. Solid lines show medians over seeds 42, 11 and 0, with individual seeds shown as faint lines; the primary setting λ = 0.10 is marked. The ≥16/20 graph is a nested sensitivity, not an independent replication.')
    cap('Figure 3. Conditional correspondence-null calibration.','(A–B) Distributions of the maximum module ranking score across 499 independently refitted random correspondence assignments under degree-stratified and refined degree/component-size nulls. Orange lines mark the observed score (99.54); dashed lines show the null 95th percentiles. Both graph-level tests reached p = 0.002, the Monte Carlo floor. (C) Strict shared core sizes (bars) and shared-identity membership Jaccard (diamonds/line). (D) Max-null adjusted module-level p-values under each null, with α = 0.05 indicated by the dashed line. Four of 52 qualifying modules passed primary calibration and all four passed the refined sensitivity; inference is conditional on the frozen graph.')
    cap('Figure 4. Edge organization within the four shared cores.','(A–D) Union representation of each frozen strict core; each node represents one HGNC gene. Blue and orange edges denote associations supported only in COPD or LUAD, respectively, and purple edges indicate the same gene pair in both layers. Node size scales with union degree. All strict core genes are retained, including genes without an edge internal to the strict core. Layout is deterministic and circular; geometry has no biological meaning. Counts under each panel distinguish layer-specific totals and exact shared pairs. This visualizes overlap of organization, not identical edges across diseases.')
    d.add_page_break();title('Main figure captions (continued)')
    cap('Figure 5. Exploratory functional annotation of the frozen cores.','All 18 Hallmark and Reactome terms meeting the Benjamini–Yekutieli (BY) criterion across 1,212 tests are shown. The x-axis is stratified observed-to-expected overlap, point size reflects the number of overlapping genes, and the right column reports BY-adjusted q-values. Thirteen terms are associated with Module 28 (including epithelial–mesenchymal transition and extracellular matrix processes) and five with Module 34 (including adaptive immune signaling). No term passed BY correction for Modules 12 or 64. Enrichment does not establish pathway activation or causality.')
    cap('Figure 6. Held-out coherence and non-disease sensitivity.','(A–B) Mean signed Spearman correlation and mean signed covariate-adjusted residual rank correlation for the four fixed cores in disease-only held-out cohorts, compared with the matched random gene-set 95th percentiles (gray bars). Adjustment includes age, sex and smoking, plus pathological stage in LUAD. Each comparison used 9,999 degree/component-size matched random sets. All four cores passed the cross-cohort conjunction Holm criterion (p = 0.0004) both before and after adjustment. (C–D) Descriptive comparison of non-disease array coherence and the medians and 2.5th–97.5th percentiles of 999 disease subsamples of matching size. These intervals are subsample distributions, not confidence intervals; no disease-group difference is claimed. Coherence in non-disease tissue also exceeded matched nulls.')
    title('Supplementary figure captions')
    cap('Figure S1. Discovery and optimization diagnostics.','(A) Observed selected-edge counts and medians across 19 coarse permutation draws for positive and negative mRNA and crossmodal association candidates under the primary selection rule. Edge counts are descriptive; the pilot empirical p-values used the total absolute association-weight sum. (B) Matched-initializer adaptive and uniform objective differences relative to greedy fits at λ = 0.10, for the two positive graphs and three seeds. Neither policy improved the objective in these comparisons.')
    cap('Figure S2. Alternative network construction thresholds and signs.','Layer-specific edge counts (A) and gene counts (B) for positive and negative backbones at reselection thresholds ≥12/20 and ≥16/20. Negative associations were retained as diagnostic variants, not used as primary coupled networks.')
    cap('Figure S3. Unadjusted held-out matched-gene-set null distributions.','For each frozen core in the COPD and LUAD held-out disease samples, 9,999 matched random gene sets were assessed by mean signed Spearman correlation; the orange line indicates the observed fixed-core value.')
    cap('Figure S4. Covariate-adjusted held-out null distributions.','As in Figure S3, using mean signed residual rank correlation after covariate adjustment in the disease samples. Each distribution contains 9,999 matched random gene sets.')
    cap('Figure S5. Non-disease comparator null distributions.','Mean signed Spearman correlation for 9,999 matched random gene sets per core and non-disease cohort. Orange lines indicate frozen-core coherence. This comparator assesses organization in non-disease arrays, not between-group differential correlation.')
    d.save(out/'Main_Tables_and_Figure_Captions.docx')

def main():
    p=argparse.ArgumentParser();p.add_argument('bundle');p.add_argument('output');a=p.parse_args()
    z=open_data(a.bundle);out=Path(a.output);(out/'Tables').mkdir(parents=True,exist_ok=True)
    for n in z.namelist():
        if n.startswith('Aggregate_Results/') and not n.endswith('/') or n in {'frozen_core_gene_inventory.csv','frozen_module_nodes.csv','frozen_module_edges_with_replication.csv','BY_significant_pathway_genes.csv','module_evidence_summary.csv','Analysis_Interpretation.md','summary.json'}:
            target=out/'Source_Data'/n;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(z.read(n))
    doc(out,z)
if __name__=='__main__':main()
