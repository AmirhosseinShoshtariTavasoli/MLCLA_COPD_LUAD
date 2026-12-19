"""Reproduce Figures 1, 7 and 8 for the extended MLCLA Phase II manuscript.
Use Python 3 (numpy, pandas, matplotlib); run from any directory.
The artwork uses only frozen aggregate review outputs, not raw expression.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'Main_Figures'
OUT.mkdir(exist_ok=True)
DATA = ROOT / 'Source_Data'
for name,digest in json.loads((DATA/'SHA256SUMS.json').read_text()).items():
    assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
BLUE='#24769A'; RED='#D27631'; DARK='#1E3445'; TEAL='#19887B'; PURPLE='#7656A1'; GRAY='#77848E'; LIGHT='#DDE4E7'
GRID='#E3E8EA'
MOD=[12,28,34,64]
plt.rcParams.update({
    'font.family':'DejaVu Sans','font.size':11,'axes.labelsize':11,
    'axes.titlesize':12.5,'axes.titleweight':'bold',
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#6F7D84','axes.linewidth':.8,'xtick.color':DARK,
    'ytick.color':DARK,'text.color':DARK,'axes.labelcolor':DARK,
    'figure.facecolor':'white','savefig.facecolor':'white',
    'pdf.fonttype':42,'ps.fonttype':42,'legend.fontsize':10,
    'xtick.labelsize':10.2,'ytick.labelsize':10.2,
    'axes.unicode_minus':True
})
def read(stage,file):
    return pd.read_csv(DATA/stage/file,encoding='utf-8-sig')
def js(stage,file):
    return json.loads((DATA/stage/file).read_text(encoding='utf-8-sig'))
def save(fig,stem):
    # Fixed canvas geometry, fully editable text and paths in PDF.
    fig.savefig(OUT/(stem+'.png'),dpi=600,facecolor='white')
    fig.savefig(OUT/(stem+'.pdf'),facecolor='white')
    plt.close(fig)
def panel(ax,l,title):
    ax.set_title(f'{l}   {title}',loc='left',pad=11)
def grid(ax,axis='y'):
    ax.grid(axis=axis,color=GRID,lw=.75)
    ax.set_axisbelow(True)

def workflow():
    # Match the original primary-workflow style, and visually separate
    # the retained core from the secondary, no-refitting extension.
    audit=read('Step09B','cohort_inventory.csv').set_index('cohort')
    conf=js('Step09C','frozen_config.json')
    summary=js('Step09A','summary.json')
    assert conf['core_sizes']=={'12':50,'28':66,'34':39,'64':39}
    assert int(audit.loc['GSE47460_GPL14550','case_candidates'])==144
    assert int(audit.loc['GSE47460_GPL14550','control_candidates'])==91
    assert int(audit.loc['GSE43458_GPL6244','complete_candidate_pairs'])==30
    assert summary['frozen_primary_unchanged'] is True
    fig=plt.figure(figsize=(11.8,8.65))
    ax=fig.add_axes([.025,.032,.95,.945])
    ax.set_xlim(0,12); ax.set_ylim(0,9.5); ax.axis('off')
    def card(x,y,w,h,title,lines,color,fill):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.025,rounding_size=0.13',
            facecolor=fill,edgecolor=color,linewidth=1.55))
        ax.text(x+.19,y+h-.23,title,fontsize=12.4,fontweight='bold',va='top',color=color)
        for i,t in enumerate(lines):
            ax.text(x+.19,y+h-.65-.33*i,t,fontsize=10.05,va='top')
    def arr(x,y,X,Y):
        ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=15,
            color=GRAY,lw=1.45,shrinkA=2.3,shrinkB=2.3))
    xs=[.17,4.18,8.19]; w=3.64; h=2.04
    y=6.92; y2=4.37
    ax.text(.17,9.24,'Primary evidence-calibrated workflow',fontsize=12.7,fontweight='bold',va='center')
    card(xs[0],y,w,h,'Discovery cohorts',[
        'COPD: GSE38974 (17 cases)','LUAD: TCGA-LUAD (117 tumors)',
        'HGNC harmonization; disease-only','Rank-based association candidates'],BLUE,'#EDF6F8')
    card(xs[1],y,w,h,'Stable, replicated edges',[
        'Stable in ≥12/20 discovery subsamples','COPD: GSE76925 + GSE57148',
        'LUAD: GSE32863','Positive edges with BY support'],TEAL,'#EAF6F3')
    card(xs[2],y,w,h,'Two-layer mRNA network',[
        '9,177 node-layer objects','11,967 intralayer edges',
        '1,596 HGNC identity links','No primary miRNA layer'],DARK,'#EFF3F5')
    arr(xs[0]+w,y+h/2,xs[1],y+h/2)
    arr(xs[1]+w,y+h/2,xs[2],y+h/2)
    card(xs[2],y2,w,h,'Calibrate correspondence',[
        'Weighted independent baselines','Greedy joint fit; λ = 0.10',
        '499 degree-matched random fits','Component-size sensitivity'],PURPLE,'#F3EFF8')
    card(xs[1],y2,w,h,'Frozen core modules',[
        '4 of 52 eligible modules','194 disjoint shared genes',
        'Exploratory pathway annotation','18 BY-significant terms'],TEAL,'#EAF6F3')
    card(xs[0],y2,w,h,'Held-out validation',[
        'COPD: GSE103174 (37 cases)','LUAD: GSE31210 (226 tumors)',
        '9,999 matched sets per test','Covariate + normal-tissue checks'],BLUE,'#EDF6F8')
    arr(xs[2]+w/2,y,xs[2]+w/2,y2+h)
    arr(xs[2],y2+h/2,xs[1]+w,y2+h/2)
    arr(xs[1],y2+h/2,xs[0]+w,y2+h/2)
    ax.plot([.17,11.83],[4.02,4.02],color=LIGHT,lw=1.2)
    ax.text(.17,3.75,'Secondary analyses on the four frozen cores',fontsize=12.7,fontweight='bold',va='center')
    ax.text(11.83,3.75,'No change to the primary graph or core membership',ha='right',va='center',fontsize=9.5,color=GRAY)
    y3=1.25; h3=2.15
    card(xs[0],y3,w,h3,'Conventional comparators',[
        'Leiden and Louvain intersections','Signed WGCNA: powers 12 and 6',
        'Matched overlap + held-out coherence','Stricter ≥16/20 backbone recurrence'],PURPLE,'#F3EFF8')
    card(xs[1],y3,w,h3,'Cohort and donor audits',[
        'COPD: 144 / 91 candidate specimens','Mapped: 111 / 56 unique donors',
        'LUAD: 30 title-linked pairs','≥80% per-core gene coverage'],BLUE,'#EDF6F8')
    card(xs[2],y3,w,h3,'Differential coherence',[
        '8 fixed-core contrasts; Holm control','9,999 specimen or pair resamples',
        'Donor-mapped and covariate checks','Common-gene and deletion sensitivity'],TEAL,'#EAF6F3')
    arr(xs[0]+w,y3+h3/2,xs[1],y3+h3/2)
    arr(xs[1]+w,y3+h3/2,xs[2],y3+h3/2)
    ax.text(.17,.91,'Historical audit',fontsize=10.5,fontweight='bold',va='center')
    ax.text(.17,.61,'Historical three-layer graph: no calibrated modules; adaptive policy: no demonstrated optimization advantage.',fontsize=10,va='center')
    ax.text(.17,.29,'Interpretation: preserved cross-context organization and conditional disease-associated differences, not causal regulation.',fontsize=10,va='center')
    save(fig,'Figure_01_Workflow')

def benchmark():
    t=read('Step09A','baseline_graph_tests.csv')
    match=read('Step09A','baseline_frozen_matches.csv')
    nested=read('Step09A','nested_frozen_recurrence.csv')
    c=read('Step09A','comparative_heldout_conjunction.csv')
    # The structural+coherence filter equals "passes_both" for the
    # independent intersections because every jointly calibrated one
    # passes held-out coherence in this particular comparison family.
    assert len(c)==35 and (c.query("method=='joint_frozen'").passes_joint_coherence==True).all()
    for method in ['leiden','louvain']:
        cc=c[c.method==method]
        assert int(cc.structurally_calibrated.sum())==int(cc.structural_and_coherence_support.sum())
    cols={'leiden':PURPLE,'louvain':TEAL}
    fig,axs=plt.subplots(2,2,figsize=(11.8,8.45))
    fig.subplots_adjust(left=.175,right=.965,top=.885,bottom=.115,wspace=.32,hspace=.61)
    handles=[Patch(color=cols[m],label=m.title()) for m in ['leiden','louvain']]
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.56,.98),ncol=2,frameon=False,title='Independent partitions (A–B)',title_fontsize=10.4)

    ax=axs[0,0];panel(ax,'A','Conventional intersection support')
    metrics=['Eligible intersections','Degree-null support','Both nulls','Held-out coherence','Both criteria']
    ys=np.arange(5)
    allcounts={}
    for j,m in enumerate(['leiden','louvain']):
        z=t[t.method==m].set_index('null')
        cc=c[c.method==m]
        v=[int(z.loc['degree','eligible_pairs']),int(z.loc['degree','calibrated_pairs']),
           int(z.loc['refined','calibrated_pairs']),int(cc.passes_joint_coherence.sum()),
           int(cc.structural_and_coherence_support.sum())]
        allcounts[m]=v
        ypos=ys+(-.17 if j==0 else .17)
        ax.barh(ypos,v,height=.29,color=cols[m])
        for yy,n in zip(ypos,v):ax.text(n+.25,yy,str(n),va='center',fontsize=10,fontweight='bold',color=cols[m])
    assert allcounts=={'leiden':[16,15,6,14,6],'louvain':[15,13,8,13,8]}
    ax.set_yticks(ys,metrics);ax.set_ylim(4.5,-.5);ax.set_xlim(0,18)
    ax.xaxis.set_major_locator(MultipleLocator(4));ax.set_xlabel('Number of intersections')
    grid(ax,'x');ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    ax.text(0,-.30,'Frozen joint cores: 4/4 supported (selected from 52).',transform=ax.transAxes,fontsize=9.2,va='top',fontweight='bold')

    ax=axs[0,1];panel(ax,'B','Overlap with the frozen cores')
    ys=np.arange(4)
    for j,m in enumerate(['leiden','louvain']):
        z=match[(match.method==m)&(match.subset=='passes_both')].set_index('frozen_module').loc[MOD]
        vals=z.full_jaccard.to_numpy(); y=ys+(-.17 if j==0 else .17)
        ax.barh(y,vals,height=.29,color=cols[m])
        for yy,v in zip(y,vals):
            label=f'{v:.3f}' if v else '0 (unmatched)'
            ax.text(v+.025,yy,label,va='center',fontsize=9.8,color=cols[m])
    ax.set_yticks(ys,[f'M{k}' for k in MOD]);ax.set_ylim(3.5,-.5)
    ax.set_xlim(0,1);ax.xaxis.set_major_locator(MultipleLocator(.25));ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    ax.set_xlabel('Full-core Jaccard similarity');grid(ax,'x')
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    ax.text(0,-.30,'Matches restricted to structurally and coherently supported intersections.',transform=ax.transAxes,fontsize=9.0,va='top',wrap=True)

    # In all three evaluated nested seeds, matched size and Jaccard were
    # identical; plot the verified common values instead of fabricated spread.
    cols_keep=['original_size','observable_size','intersection','full_jaccard','conditional_jaccard']
    assert (nested.groupby('frozen_module')[cols_keep].nunique()==1).all().all()
    assert set(nested.seed)=={42,11,0}
    nn=nested[nested.seed==42].set_index('frozen_module').loc[MOD]
    assert nn.original_size.sum()==194
    x=np.arange(len(MOD)); width=.24
    ax=axs[1,0];panel(ax,'C','Stricter-backbone gene recovery')
    for j,(col,lab,color) in enumerate([('original_size','Original',DARK),('observable_size','Observable',GRAY),('intersection','Recovered',TEAL)]):
        vv=nn[col].to_numpy(); xx=x+(j-1)*width
        ax.bar(xx,vv,width=width*.90,label=lab,color=color)
        for a,b in zip(xx,vv):ax.text(a,b+1.6,str(int(b)),ha='center',va='bottom',fontsize=9.4,color=color)
    ax.set_xticks(x,[f'M{k}' for k in MOD]);ax.set_ylabel('Number of genes');ax.set_ylim(0,83)
    ax.set_yticks([0,20,40,60,80]);grid(ax);ax.legend(loc='upper left',ncol=3,frameon=False,columnspacing=.8,handlelength=1,fontsize=9.3)
    ax.set_xlabel('Frozen core (nested shared universe: 873 genes)',fontsize=10.2)

    ax=axs[1,1];panel(ax,'D','Nested-core recurrence')
    for j,(col,lab,color) in enumerate([('full_jaccard','Full core',BLUE),('conditional_jaccard','Observable universe',TEAL)]):
        v=nn[col].to_numpy();xx=x+(-.17 if j==0 else .17)
        ax.bar(xx,v,width=.28,label=lab,color=color)
        for a,b in zip(xx,v):ax.text(a,b+.025,f'{b:.3f}',ha='center',va='bottom',fontsize=9,color=color)
    ax.set_xticks(x,[f'M{k}' for k in MOD]);ax.set_ylim(0,1.08);ax.set_yticks([0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'));ax.set_ylabel('Jaccard similarity')
    ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=9.3,handlelength=1,columnspacing=1.05);grid(ax)
    ax.set_xlabel('Identical recurrence across seeds 42, 11 and 0',fontsize=10.2)
    fig.text(.175,.026,'A–B: existing held-out cohorts reused. C–D: nested coverage and recurrence are descriptive, not new calibration tests.',fontsize=9.7,color=DARK)
    save(fig,'Figure_07_Conventional_Comparison_and_Recurrence')

def differential():
    p=read('Step09C','primary_differential_coherence.csv')
    s=read('Step09C','covariate_sensitivity.csv')
    c=read('Step09D','common_gene_sensitivity.csv')
    conf=js('Step09C','frozen_config.json')
    assert len(p)==8 and p.passes_holm.sum()==3
    assert p.valid_draws.eq(conf['primary_draws']).all()
    assert s.valid_draws.eq(conf['sensitivity_draws']).all() and c.valid_draws.eq(conf['sensitivity_draws']).all()
    ids=['GSE47460_GPL14550','GSE43458_GPL6244']
    for cohort in ids:
        assert set(p.loc[p.cohort==cohort,'community'])==set(MOD)
        assert set(c.loc[c.cohort==cohort,'community'])==set(MOD)
    assert c.groupby('community').covered_genes.nunique().eq(1).all()
    assert c.set_index(['cohort','community']).primary_delta.sort_index().sub(p.set_index(['cohort','community']).estimate.sort_index()).abs().max()<1e-12
    fig=plt.figure(figsize=(12.1,8.45))
    # Shared forest-plot geometry and common effect scale across all panels.
    l=[.125,.615]; top=.605; bottom=.185; w=.315; h=.274
    axs=[fig.add_axes([l[0],top,w,h]),fig.add_axes([l[1],top,w,h]),
         fig.add_axes([l[0],bottom,w,h]),fig.add_axes([l[1],bottom,w,h])]
    def base(ax,l,title,subtitle,ylab,offset=False):
        ax.text(0,1.22,f'{l}   {title}',transform=ax.transAxes,ha='left',va='bottom',fontsize=12.7,fontweight='bold')
        ax.text(0,1.07,subtitle,transform=ax.transAxes,ha='left',va='bottom',fontsize=9.9)
        ax.set_xlim(-.4,.42); ax.set_ylim(3.55,-.55)
        ax.set_yticks(range(4),ylab)
        ax.set_xticks([-.4,-.2,0,.2,.4]);ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        ax.axvline(0,color=GRAY,ls='--',lw=1.1,zorder=1);grid(ax,'x')
        ax.set_xlabel('Δ coherence (disease − comparator)',fontsize=10.4)
        ax.tick_params(axis='y',length=0); ax.spines['left'].set_visible(False)
    def points(ax,t,color,marker,offset=0,signif=False):
        for i,(_,r) in enumerate(t.iterrows()):
            y=i+offset;est=r.estimate;lo=r.basic_ci_low;hi=r.basic_ci_high
            fill=color if (not signif or bool(r.passes_holm)) else 'white'
            ax.errorbar(est,y,xerr=np.array([[est-lo],[hi-est]]),fmt=marker,
                color=color,markerfacecolor=fill,markeredgecolor=color,markeredgewidth=1.3,
                markersize=6.7,elinewidth=1.55,capsize=3.6,capthick=1.25,zorder=4)
    for j,(ax,cohort,col,mark,title,sub) in enumerate([
        (axs[0],ids[0],BLUE,'o','COPD primary comparison','GSE47460 · 144 cases, 91 controls'),
        (axs[1],ids[1],RED,'s','LUAD primary comparison','GSE43458 · 30 candidate tumor–normal pairs')
    ]):
        t=p[p.cohort==cohort].set_index('community').loc[MOD]
        ylabels=[f'M{k}  ({int(t.loc[k,"covered_genes"])}/{int(t.loc[k,"original_core_size"])})' for k in MOD]
        base(ax,'AB'[j],title,sub,ylabels);points(ax,t,col,mark,signif=True)
        tx=ax.get_yaxis_transform()
        ax.text(1.055,1.07,'Holm p',transform=ax.transAxes,fontsize=10.2,fontweight='bold',ha='left',va='bottom',clip_on=False)
        for i,(_,r) in enumerate(t.iterrows()):
            ax.text(1.055,i,f'{r.holm_p:.4f}',transform=tx,va='center',ha='left',fontsize=10.3,
                    color=col if r.passes_holm else DARK,fontweight='bold' if r.passes_holm else 'normal',clip_on=False)
    ax=axs[2]
    cg=c[c.cohort==ids[0]].set_index('community').loc[MOD].covered_genes
    base(ax,'C','Common-gene sensitivity','Same measured genes across cohorts · 4,999 draws',[f'M{k}  ({cg[k]} genes)' for k in MOD])
    for cohort,col,mark,offset in [(ids[0],BLUE,'o',-.16),(ids[1],RED,'s',.16)]:
        t=c[c.cohort==cohort].set_index('community').loc[MOD]
        points(ax,t,col,mark,offset=offset)
    ax.legend(handles=[Line2D([0],[0],color=BLUE,marker='o',label='COPD',lw=1.5),
        Line2D([0],[0],color=RED,marker='s',label='LUAD',lw=1.5)],
        loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,frameon=False)
    ax=axs[3]
    base(ax,'D','COPD covariate sensitivity','Identical subset: 143 cases, 78 controls · 4,999 draws',[f'M{k}' for k in MOD])
    for analysis,col,mark,off in [('same_subset_unadjusted',BLUE,'o',-.16),('age_sex_ever_smoking_adjusted',TEAL,'D',.16)]:
        t=s[s.analysis==analysis].set_index('community').loc[MOD]
        points(ax,t,col,mark,offset=off)
    ax.legend(handles=[Line2D([0],[0],color=BLUE,marker='o',label='Unadjusted',lw=1.5),
        Line2D([0],[0],color=TEAL,marker='D',label='Age, sex, ever-smoking adjusted',lw=1.5)],
        loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,frameon=False,fontsize=9.4,columnspacing=1)
    fig.text(.125,.059,'A–B: 9,999 draws; measured/original genes in parentheses. Filled markers and bold p-values: Holm p ≤ 0.05 (8 tests).',fontsize=9.6)
    fig.text(.125,.028,'All intervals are pointwise 95% basic bootstrap CIs. C–D are descriptive; candidate donor independence and pair links remain unverified.',fontsize=9.6)
    save(fig,'Figure_08_Differential_Coherence')

if __name__=='__main__':
    workflow();benchmark();differential()
    print('Created Figures 1, 7 and 8 in PNG (600 dpi) and vector PDF.')
