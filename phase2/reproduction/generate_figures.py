"""Generate manuscript artwork from the verified Step08A review bundle.
Usage: python generate_figures.py PATH_TO_STEP08A_REVIEW_ZIP OUTPUT_DIRECTORY
Requires numpy, pandas, matplotlib, scipy (Python 3.12 tested).
"""
import argparse, io, zipfile, json, hashlib, textwrap
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch
from matplotlib.collections import LineCollection
from matplotlib.ticker import FixedLocator,FuncFormatter
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
PIN='a4922a9f6756db432546ab3b93da83599673580b0a31d3e90cb6a1b8ebcb60d6'
BLUE='#24769A'; RED='#D27631'; DARK='#1E3445'; TEAL='#19887B'; PURPLE='#7656A1'; GRAY='#77848E'; LIGHT='#DDE4E7'
MC={12:'#6890A5',28:'#19887B',34:'#7656A1',64:'#D27631'}
MOD=[12,28,34,64]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#6F7D84','axes.linewidth':.8,'xtick.color':DARK,'ytick.color':DARK,'text.color':DARK,'axes.labelcolor':DARK,'figure.facecolor':'white','savefig.facecolor':'white','pdf.fonttype':42,'ps.fonttype':42,'legend.fontsize':9})
def open_data(path):
    b=Path(path).read_bytes()
    if hashlib.sha256(b).hexdigest()!=PIN:raise ValueError('Step08A ZIP digest differs')
    z=zipfile.ZipFile(io.BytesIO(b));m=json.loads(z.read('output_sha256.json'))
    assert len(m)==44 and all(hashlib.sha256(z.read(n)).hexdigest()==v for n,v in m.items())
    return z
def table(z,n):return pd.read_csv(io.BytesIO(z.read(n)),encoding='utf-8-sig')
def ag(z,n):return table(z,'Aggregate_Results/'+n+'.csv')
def js(z,n):return json.loads(z.read('Aggregate_Results/'+n+'.json'))
def panel(ax,l,title):
    ax.set_title(f'{l}   {title}',loc='left',pad=10)
def grid(ax,axis='y'):ax.grid(axis=axis,color='#E3E8EA',lw=.65);ax.set_axisbelow(True)
def save(fig,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path.with_suffix('.png'),dpi=350,bbox_inches='tight',pad_inches=.12)
    fig.savefig(path.with_suffix('.pdf'),bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
def fmt_int(n):return f'{int(n):,}'
def workflow(z,out):
    fig,ax=plt.subplots(figsize=(11.6,6.6));ax.set_xlim(0,12);ax.set_ylim(0,7);ax.axis('off')
    def card(x,y,w,h,title,lines,color,fill):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.025,rounding_size=0.13',facecolor=fill,edgecolor=color,linewidth=1.5))
        ax.text(x+.19,y+h-.23,title,fontsize=12,fontweight='bold',va='top',color=color)
        for i,t in enumerate(lines):ax.text(x+.19,y+h-.66-.33*i,t,fontsize=9.4,va='top')
    def arr(x,y,X,Y):ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=14,color=GRAY,lw=1.35,shrinkA=2,shrinkB=2))
    w=3.63;xs=[.25,4.18,8.11];h=2.08;y=4.37
    card(xs[0],y,w,h,'Discovery cohorts',['COPD: GSE38974 (17 cases)','LUAD: TCGA-LUAD (117 tumors)','HGNC harmonization; disease-only','Rank-based association candidates'],BLUE,'#EDF6F8')
    card(xs[1],y,w,h,'Stable, replicated edges',['20 discovery subsamples','COPD: GSE76925 + GSE57148','LUAD: GSE32863','Positive edges with BY support'],TEAL,'#EAF6F3')
    card(xs[2],y,w,h,'Two-layer mRNA network',['9,177 node-layer objects','11,967 intralayer edges','1,596 HGNC identity links','No primary miRNA layer'],DARK,'#EFF3F5')
    arr(xs[0]+w,y+h/2,xs[1],y+h/2);arr(xs[1]+w,y+h/2,xs[2],y+h/2)
    y2=1.65
    card(xs[2],y2,w,h,'Correspondence calibration',['Weighted independent baselines','Greedy joint fit; λ = 0.10','499 degree-matched random fits','Component-size sensitivity'],PURPLE,'#F3EFF8')
    card(xs[1],y2,w,h,'Frozen core modules',['4 of 52 qualifying modules','194 disjoint shared genes','Exploratory pathway annotation','18 BY-significant terms'],TEAL,'#EAF6F3')
    card(xs[0],y2,w,h,'Held-out validation',['COPD: GSE103174 (37 cases)','LUAD: GSE31210 (226 tumors)','9,999 matched sets per test','Covariate + normal-tissue checks'],BLUE,'#EDF6F8')
    arr(xs[2]+w/2,y,xs[2]+w/2,y2+h);arr(xs[2],y2+h/2,xs[1]+w,y2+h/2);arr(xs[1],y2+h/2,xs[0]+w,y2+h/2)
    ax.text(.25,.95,'Historical audit',fontsize=10.4,fontweight='bold',color=DARK)
    ax.text(.25,.62,'Original graph: no calibrated modules; adaptive policy: no demonstrated advantage.',fontsize=9.6)
    ax.text(.25,.32,'Interpretation: preserved cross-context co-expression, not disease-specific regulation or causal inference.',fontsize=9.6)
    save(fig,out/'Main_Figures'/'Figure_01_Workflow')
def figure2(z,out):
    st=ag(z,'Step05B_stability_null_summary');st=st[(st.rule=='primary')&st.graph.isin(['COPD_mRNA_positive','LUAD_mRNA_positive'])].set_index('graph')
    g=ag(z,'Step06A_graph_summary').set_index('graph');fit=ag(z,'Step06C_joint_fit_summary')
    fig,axs=plt.subplots(2,2,figsize=(10.7,7.8),layout='constrained')
    ax=axs[0,0];panel(ax,'A','Positive association filtering')
    for j,d in enumerate(['COPD','LUAD']):
        r=st.loc[d+'_mRNA_positive'];v=[r.observed_edges,r.stable_ge_06,g.loc['positive_60',d.lower()+'_edges']]
        y=np.arange(3)+j*.34
        ax.scatter(v,y,s=58,color=[BLUE,RED][j],label=d,zorder=3)
        for yi,vi in zip(y,v):ax.text(vi*1.07,yi,fmt_int(vi),va='center',fontsize=8.5)
    ax.set_yticks(np.arange(3)+.17,['Discovery candidates','Stable ≥12/20','Externally supported']);ax.invert_yaxis();ax.set_xscale('log');ax.set_xlim(1700,310000);ax.set_xlabel('Edges (log scale)');ax.legend(frameon=False,loc='lower right');grid(ax,'x')
    ax=axs[0,1];panel(ax,'B','Genuine layer membership')
    vals=[1338,1596,4647];labels=['COPD only','Shared','LUAD only'];left=0
    for v,l,c in zip(vals,labels,[BLUE,TEAL,RED]):
        ax.barh(0,v,left=left,height=.38,color=c);ax.text(left+v/2,0,f'{fmt_int(v)}\n{l}',ha='center',va='center',color='white',fontsize=9,fontweight='bold');left+=v
    ax.set_xlim(0,sum(vals));ax.set_ylim(-.9,.9);ax.set_yticks([]);ax.set_xlabel('7,581 distinct HGNC genes')
    ax.text(0,.55,'2,934 COPD nodes  ·  6,243 LUAD nodes',fontsize=10)
    ax.text(0,-.52,'68 exact shared intralayer gene pairs',fontsize=9.5)
    ax.text(0,-.68,'Conditional edge Jaccard = 0.0383',fontsize=9.5)
    for s in ('left','bottom'):ax.spines[s].set_visible(False)
    ax.tick_params(axis='x',bottom=False,labelbottom=False)
    for ax,l,metric,title in [(axs[1,0],'C','mean_Q','Within-layer modularity'),(axs[1,1],'D','alignment','Cross-layer identity alignment')]:
        panel(ax,l,title)
        for graph,c,mark in [('positive_60',BLUE,'o'),('positive_80',GRAY,'s')]:
            t=fit[(fit.graph==graph)&(fit.policy=='greedy')&(fit.initializer=='matched_leiden')]
            for seed,sub in t.groupby('seed'):
                sub=sub.sort_values('coupling');ax.plot(sub.coupling,sub[metric],color=c,alpha=.25,lw=1)
            u=t.groupby('coupling')[metric].median()
            ax.plot(u.index,u.values,marker=mark,color=c,lw=2,label='Primary ≥12/20' if graph=='positive_60' else 'Nested ≥16/20')
        ax.axvline(.10,color=TEAL,ls='--',lw=1);ax.set_xlabel('Coupling λ');ax.set_ylabel('Mean Q' if metric=='mean_Q' else 'Fraction aligned');grid(ax);ax.legend(frameon=False,loc='best')
        if metric=='alignment':ax.set_ylim(0,1.05)
    save(fig,out/'Main_Figures'/'Figure_02_Backbone_and_Coupling')
def figure3(z,out):
    obs=js(z,'Step06D_observed_metrics')['max_ranking_score'];s=table(z,'module_evidence_summary.csv')
    fig,axs=plt.subplots(2,2,figsize=(10.6,7.5),layout='constrained')
    for ax,l,stage,title in [(axs[0,0],'A','Step06D','Degree-stratified correspondence null'),(axs[0,1],'B','Step06E','Degree and component-size null')]:
        d=ag(z,stage+'_null_draw_metrics');v=d.max_ranking_score;panel(ax,l,title)
        ax.hist(v,bins=np.linspace(min(20,v.min()-1),105,35),color=BLUE,edgecolor='white',linewidth=.5)
        ax.set_ylim(0,ax.get_ylim()[1]*1.18);ax.axvline(obs,color=RED,lw=2.2);ax.axvline(np.quantile(v,.95),color=GRAY,ls='--')
        ax.text(obs-1,ax.get_ylim()[1]*.85,'Observed\n99.54',ha='right',va='top',color=RED,fontsize=9)
        ax.text(.03,.93,'499 null fits; p = 0.002',transform=ax.transAxes,va='top',fontsize=9,bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
        ax.set_xlim(min(20,v.min()-1),107);ax.set_xlabel('Maximum module ranking score');ax.set_ylabel('Null draws')
    ax=axs[1,0];panel(ax,'C','Strict shared core and graph overlap');x=np.arange(4);ax.bar(x,s.core_size,color=[MC[k] for k in MOD],width=.58)
    for i,r in s.iterrows():ax.text(i,r.core_size+1,f'{r.core_size} genes',ha='center',fontsize=9)
    ax.set_xticks(x,[f'M{k}' for k in MOD]);ax.set_ylabel('Strict core genes');ax.set_ylim(0,77);grid(ax)
    twin=ax.twinx();twin.spines['top'].set_visible(False);twin.spines['right'].set_visible(True);twin.plot(x,s.shared_identity_jaccard,color=DARK,marker='D',ms=5,lw=1.2);twin.set_ylabel('Shared-identity Jaccard');twin.set_ylim(0,1.05);twin.set_yticks([0,.25,.5,.75,1]);twin.grid(False)
    ax=axs[1,1];panel(ax,'D','Module-wise max-null adjusted p')
    y=np.arange(4);ax.scatter(s.primary_max_null_p,y-.12,c=BLUE,s=50,label='Degree',zorder=3);ax.scatter(s.component_degree_max_null_p,y+.12,c=TEAL,marker='D',s=42,label='Degree + component',zorder=3)
    ax.set_xscale('log');ax.axvline(.05,color=GRAY,ls='--');ax.set_xlim(.0012,.11);ax.set_yticks(y,[f'M{k}' for k in MOD]);ax.invert_yaxis();ax.set_xlabel('Adjusted p (log scale)');grid(ax,'x');ax.legend(frameon=True,facecolor='white',edgecolor='none',framealpha=1,loc='upper right')
    save(fig,out/'Main_Figures'/'Figure_03_Null_Calibration')
def figure4(z,out):
    genes=table(z,'frozen_core_gene_inventory.csv');edges=table(z,'frozen_module_edges_with_replication.csv');edges=edges[edges.both_strict_core==True]
    fig,axs=plt.subplots(2,2,figsize=(10.8,8.4),layout='constrained')
    # Deterministic circular layout by union-connected component; topology, not geometry, is evidence.
    for ax,k,l in zip(axs.ravel(),MOD,'ABCD'):
        gs=genes[genes.community==k].sort_values('hgnc_id');ids=gs.hgnc_id.tolist();idx={h:i for i,h in enumerate(ids)};n=len(ids)
        es=edges[edges.community==k];p={d:{tuple(sorted((a,b))) for a,b in zip(es[es.layer==d].gene_a,es[es.layer==d].gene_b)} for d in ['COPD','LUAD']}
        union=p['COPD']|p['LUAD'];common=p['COPD']&p['LUAD'];adj=np.zeros((n,n),dtype=int)
        for a,b in union:adj[idx[a],idx[b]]=adj[idx[b],idx[a]]=1
        nc,lab=connected_components(csr_matrix(adj),directed=False)
        # Cluster components along circular ordering; tie-break by HGNC, then degree.
        comps=sorted([np.where(lab==i)[0].tolist() for i in range(nc)],key=lambda x:(-len(x),min(x)))
        order=[i for comp in comps for i in sorted(comp,key=lambda j:(-adj[j].sum(),j))]
        angles=np.linspace(np.pi/2,np.pi/2+2*np.pi,n,endpoint=False);pos=np.zeros((n,2))
        for i,a in zip(order,angles):pos[i]=[np.cos(a),np.sin(a)]
        for pairs,c,w,alpha in [(p['COPD']-common,BLUE,.95,.62),(p['LUAD']-common,RED,.95,.62),(common,PURPLE,2.1,.95)]:
            if pairs:ax.add_collection(LineCollection([[pos[idx[a]],pos[idx[b]]] for a,b in sorted(pairs)],colors=c,lw=w,alpha=alpha,zorder=1))
        deg=adj.sum(axis=1);ax.scatter(pos[:,0],pos[:,1],s=22+deg*9,facecolors='white',edgecolors=DARK,lw=.9,zorder=2)
        ax.set_aspect('equal');ax.set_xlim(-1.16,1.16);ax.set_ylim(-1.24,1.16);ax.axis('off');panel(ax,l,f'Module {k} · {n} core genes')
        ax.text(0,-1.15,f'COPD {len(p["COPD"])}   |   LUAD {len(p["LUAD"])}   |   shared {len(common)}',ha='center',fontsize=9)
    fig.legend(handles=[Line2D([0],[0],color=BLUE,lw=2,label='COPD only'),Line2D([0],[0],color=RED,lw=2,label='LUAD only'),Line2D([0],[0],color=PURPLE,lw=3,label='Both layers'),Line2D([0],[0],marker='o',color='none',markerfacecolor='white',markeredgecolor=DARK,label='Shared gene')],loc='outside lower center',ncols=4,frameon=False)
    save(fig,out/'Main_Figures'/'Figure_04_Core_Networks')
def shorten(term):
    t=term.removeprefix('HALLMARK_').removeprefix('REACTOME_').replace('_',' ').lower()
    return t.replace('extracellular matrix','ECM').replace('ecm','ECM').replace('epithelial mesenchymal transition','Epithelial–mesenchymal transition').replace('cd28','CD28').replace('tcr','TCR').replace('pdgf','PDGF')
def figure5(z,out):
    f=ag(z,'Step07A_BY_significant_pathways').sort_values(['community','stratified_q_BY'],ascending=[True,False])
    labs=[shorten(x) for x in f.term]
    labels=[textwrap.fill(t,48) for t in labs]
    fig,ax=plt.subplots(figsize=(10.8,8.3),layout='constrained');y=np.arange(len(f))
    for k in [28,34]:
        m=f.community==k;ax.scatter(f.loc[m,'stratified_fold_enrichment'],y[m],s=f.loc[m,'overlap']*18,c=MC[k],alpha=.85,edgecolor='white',lw=.6,label=f'Module {k}')
    ax.set_yticks(y,labels,fontsize=8.6);ax.set_xlabel('Stratified observed / expected gene overlap');grid(ax,'x');ax.set_xlim(0,8.9)
    ax.axvline(1,color=GRAY,ls='--',lw=1)
    for i,r in enumerate(f.itertuples()):ax.text(8.7,i,f'{r.stratified_q_BY:.1e}',ha='right',va='center',fontsize=8.2)
    ax.text(8.7,len(f)-.12,'BY q',ha='right',va='bottom',fontweight='bold',fontsize=9)
    ax.set_ylim(-.75,len(f)+.15)
    handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor=MC[k],markeredgecolor='none',label=f'Module {k}',markersize=7) for k in [28,34]]
    handles += [plt.scatter([],[],s=n*18,facecolor='none',edgecolor=GRAY,label=f'{n} genes') for n in [5,15,27]]
    ax.legend(handles=handles,ncols=3,loc='lower center',bbox_to_anchor=(.5,-.17),frameon=False)
    save(fig,out/'Main_Figures'/'Figure_05_Functional_Enrichment')
def figure6(z,out):
    s=table(z,'module_evidence_summary.csv').set_index('community').loc[MOD];raw=ag(z,'Step07C_module_coherence');adj=ag(z,'Step07D_adjusted_module_coherence')
    fig,axs=plt.subplots(2,2,figsize=(10.3,7.5),layout='constrained');x=np.arange(4)
    for j,(d,a,n,n0) in enumerate([('COPD','GSE103174',37,16),('LUAD','GSE31210',226,20)]):
        ax=axs[0,j];panel(ax,'AB'[j],f'{d} held-out coherence (n = {n})')
        o=raw[raw.cohort==a].set_index('community').loc[MOD];q=adj[adj.cohort==a].set_index('community').loc[MOD]
        ax.vlines(x-.12,0,o.null_q95,color=GRAY,lw=6,alpha=.38,label='Matched-null 95th percentile');ax.vlines(x+.12,0,q.null_q95,color=GRAY,lw=6,alpha=.38)
        ax.scatter(x-.12,o.observed,color=BLUE,s=54,label='Unadjusted',zorder=3)
        ax.scatter(x+.12,q.observed,color=TEAL,marker='D',s=45,label='Covariate-adjusted',zorder=3)
        ax.set_ylabel('Mean signed correlation');ax.set_xticks(x,[f'M{k}' for k in MOD]);ax.set_ylim(0,.82);grid(ax)
        if j==0:ax.legend(frameon=False,fontsize=8,loc='upper left')
        ax=axs[1,j];panel(ax,'CD'[j],f'{d} versus non-disease tissue')
        med=s[d+'_equal_n_disease_median'];lo=s[d+'_equal_n_disease_q025'];hi=s[d+'_equal_n_disease_q975']
        ax.errorbar(x-.12,med,yerr=[med-lo,hi-med],fmt='o',color=BLUE,capsize=3,label=f'Disease subsamples (n = {n0})')
        ax.scatter(x+.12,s[d+'_non_disease_rho'],marker='s',color=RED,s=44,label=f'Non-disease (n = {n0})',zorder=3)
        ax.set_xticks(x,[f'M{k}' for k in MOD]);ax.set_ylabel('Mean signed Spearman ρ');ax.set_ylim(0,.82);grid(ax)
        ax.legend(frameon=False,loc='upper left',fontsize=8)
    save(fig,out/'Main_Figures'/'Figure_06_Heldout_Validation')
def supp1(z,out):
    st=ag(z,'Step05B_stability_null_summary');st=st[st.rule=='primary'].copy()
    fig,axs=plt.subplots(1,2,figsize=(10.7,5.1),layout='constrained')
    ax=axs[0];panel(ax,'A','Discovery null pilot')
    names=[v.replace('_mRNA_',' mRNA\n').replace('_crossmodal_',' miRNA–mRNA\n') for v in st.graph];y=np.arange(len(st));ax.scatter(st.observed_edges,y-.10,c=BLUE,s=48,label='Observed');ax.scatter(st.null_median_edges,y+.10,c=GRAY,marker='D',s=40,label='Null median');ax.set_yticks(y,names,fontsize=8.5);ax.invert_yaxis();ax.set_xscale('log');ax.set_xlabel('Selected edges (log scale)');grid(ax,'x');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.14),ncols=2)
    ax=axs[1];panel(ax,'B','Adaptive and uniform policy ablation')
    f=ag(z,'Step06C_policy_ablation');labels=[f'{g.split("_")[1]}% · seed {s}' for g,s in zip(f[f.policy=='adaptive'].graph,f[f.policy=='adaptive'].seed)]
    y=np.arange(6)
    for j,(p,c) in enumerate([('adaptive',PURPLE),('uniform',GRAY)]):
        t=f[f.policy==p];ax.barh(y+(j-.5)*.32,t.delta_F_vs_greedy*1000,height=.29,color=c,label=p.title())
    ax.set_yticks(y,labels);ax.invert_yaxis();ax.axvline(0,color=DARK,lw=.8);ax.set_xlabel('Objective difference vs greedy (× 10⁻³)');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.14),ncols=2);grid(ax,'x')
    save(fig,out/'Supplementary_Figures'/'Figure_S01_Diagnostics')
def supp2(z,out):
    g=ag(z,'Step06A_graph_summary');fig,axs=plt.subplots(1,2,figsize=(10.3,4.3),layout='constrained')
    labels=['Positive 60%','Positive 80%','Negative 60%','Negative 80%'];x=np.arange(4)
    for ax,l,title,metric in [(axs[0],'A','Layer edge counts','edges'),(axs[1],'B','Layer gene counts','nodes')]:
        panel(ax,l,title)
        ax.bar(x-.16,g['copd_'+metric],width=.32,color=BLUE,label='COPD');ax.bar(x+.16,g['luad_'+metric],width=.32,color=RED,label='LUAD')
        ax.set_xticks(x,labels,rotation=22,ha='right');ax.set_ylabel('Number of '+metric);grid(ax);ax.legend(frameon=False)
    save(fig,out/'Supplementary_Figures'/'Figure_S02_Graph_Variants')
def supp_null(z,out,kind,filename):
    if kind=='primary':
        d=ag(z,'Step07C_null_draws').rename(columns={'mean_signed_spearman':'rho'});obs=ag(z,'Step07C_module_coherence')
    else:
        d=ag(z,'Step07D_null_draws');d=d[d.kind==kind].rename(columns={'mean_signed_correlation':'rho'})
        obs=ag(z,'Step07D_adjusted_module_coherence' if kind=='adjusted_disease' else 'Step07D_non_disease_module_coherence')
    fig,axs=plt.subplots(2,4,figsize=(12,5.5),layout='constrained')
    for i,(a,label) in enumerate([('GSE103174','COPD'),('GSE31210','LUAD')]):
        for j,k in enumerate(MOD):
            ax=axs[i,j];v=d[(d.cohort==a)&(d.community==k)].rho;o=obs[(obs.cohort==a)&(obs.community==k)].iloc[0].observed
            ax.hist(v,bins=32,color=LIGHT,edgecolor=BLUE,lw=.3);ax.axvline(o,color=RED,lw=1.8);ax.set_xlim(min(-.03,v.min()-.01),.81);ax.set_title(f'{label} M{k}',loc='left',fontsize=10)
            ax.text(.95,.91,f'obs. {o:.3f}',transform=ax.transAxes,ha='right',va='top',color=RED,fontsize=8)
            ax.set_xlabel('Mean correlation');ax.set_ylabel('Draws' if j==0 else '')
    save(fig,out/'Supplementary_Figures'/filename)
def main():
    p=argparse.ArgumentParser();p.add_argument('bundle');p.add_argument('output');a=p.parse_args();out=Path(a.output);z=open_data(a.bundle)
    for fn in (workflow,figure2,figure3,figure4,figure5,figure6,supp1,supp2):
        fn(z,out);print('Rendered',fn.__name__,flush=True)
    for typ,fn in [('primary','Figure_S03_Primary_Heldout_Nulls'),('adjusted_disease','Figure_S04_Adjusted_Heldout_Nulls'),('non_disease_comparator','Figure_S05_Nondisease_Nulls')]:
        supp_null(z,out,typ,fn);print('Rendered',fn,flush=True)
if __name__=='__main__':main()
