from pathlib import Path
import pandas as pd,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'Supplementary_Data'/'Step09_Extension'/'Step09D'
g=pd.read_csv(DATA/'gene_deletion_summary.csv').query("analysis=='primary'")
s=pd.read_csv(DATA/'specimen_deletion_summary.csv')
mods=[12,28,34,64]; dark='#1E3445'; teal='#19887B'; purple='#7656A1'; gray='#77848E'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':gray,'text.color':dark,'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,'pdf.fonttype':42})
fig,axs=plt.subplots(1,2,figsize=(11.6,4.7),sharex=True)
fig.subplots_adjust(left=.085,right=.97,top=.75,bottom=.22,wspace=.24)
for ax,id,title in zip(axs,['GSE47460_GPL14550','GSE43458_GPL6244'],['A   COPD specimen deletion','B   LUAD pair deletion']):
 gg=g[g.cohort==id].set_index('community').loc[mods];ss=s[s.cohort==id].set_index('community').loc[mods]
 assert np.allclose(gg.observed_delta,ss.observed_delta)
 for i,m in enumerate(mods):
  obs=gg.loc[m,'observed_delta']
  for y,col,lo,hi in [(i-.15,purple,gg.loc[m,'loo_min'],gg.loc[m,'loo_max']),(i+.15,teal,ss.loc[m,'min_delta'],ss.loc[m,'max_delta'])]:
   assert lo<=hi
   ax.hlines(y,lo,hi,color=col,lw=2.2);ax.vlines([lo,hi],y-.075,y+.075,color=col,lw=1.3)
   ax.scatter(obs,y,s=25,color=dark,zorder=3)
 ax.set_yticks(range(4),[f'M{x}' for x in mods]);ax.set_ylim(3.55,-.55);ax.set_xlim(-.24,.28)
 ax.axvline(0,color=gray,ls='--',lw=1);ax.grid(axis='x',color='#DDE4E7',lw=.8);ax.set_axisbelow(True)
 ax.set_title(title,loc='left',fontweight='bold',pad=10,fontsize=12.4)
 ax.set_xlabel('Δ coherence (disease − comparator)')
 ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
fig.legend(handles=[Line2D([0],[0],color=purple,lw=2.2,label='Leave-one-gene-out range'),Line2D([0],[0],color=teal,lw=2.2,label='Leave-one-specimen/pair-out range'),Line2D([0],[0],marker='o',color=dark,lw=0,label='Full-sample estimate')],loc='upper center',bbox_to_anchor=(.5,.985),frameon=False,ncol=3,fontsize=10)
fig.text(.085,.072,'Primary gene sets only; all deletion estimates in each of the eight primary comparisons retained the original sign.',fontsize=10)
fig.text(.085,.035,'Ranges describe influence, not confidence intervals or new hypothesis tests. Candidate independence and pairing remain unverified.',fontsize=9.7)
out=ROOT/'Supplementary_Figures'
for ext in ['png','pdf']:fig.savefig(out/f'Figure_S06_Deletion_Influence.{ext}',dpi=600,facecolor='white')
