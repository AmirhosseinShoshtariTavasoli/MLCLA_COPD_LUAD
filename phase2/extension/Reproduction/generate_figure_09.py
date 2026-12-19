"""Generate manuscript Figure 9 from the public Step10 reviewed aggregates."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'Supplementary'/'Supplementary_Data'
OUT=ROOT/'Main_Figures'
A=pd.read_csv(DATA/'Step10_Extension/Step10A1/donor_mapped_differential_coherence.csv')
B=pd.read_csv(DATA/'Step10_Extension/Step10B1/best_core_module_overlaps.csv')
C=pd.read_csv(DATA/'Step10_Extension/Step10B2/frozen_match_contrasts.csv')
F=pd.read_csv(DATA/'Step09_Extension/Step09C/primary_differential_coherence.csv')
print(F.columns.tolist())
mods=[12,28,34,64];labels=['M'+str(m) for m in mods]
F=F[F.cohort=='GSE47460_GPL14550'].set_index('community').loc[mods]
A=A.set_index('community').loc[mods]
blue='#24769A';orange='#D27631';teal='#19887B';gray='#697B85';dark='#1E3445';light='#E3E8EA'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.titlesize':12,'axes.titleweight':'bold','axes.labelsize':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':gray,'text.color':dark,'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,'pdf.fonttype':42,'legend.fontsize':9.2})
fig,axs=plt.subplots(2,2,figsize=(11.6,8.35));fig.subplots_adjust(left=.095,right=.965,top=.89,bottom=.105,hspace=.48,wspace=.31)
y=np.arange(4)
def forest(ax,x,lo,hi,ys,color,marker,label):
 ax.errorbar(x,ys,xerr=[x-lo,hi-x],fmt=marker,color=color,ecolor=color,capsize=3,markersize=5.5,elinewidth=1.5,label=label,zorder=3)
def setup(ax,title,xlabel,xlim):
 ax.set_title(title,loc='left',pad=10);ax.set_yticks(y,labels);ax.set_ylim(3.55,-.55);ax.set_xlim(*xlim)
 ax.set_xlabel(xlabel);ax.grid(axis='x',color=light,lw=.7);ax.set_axisbelow(True);ax.axvline(0,color=gray,lw=1,ls='--')
ax=axs[0,0];setup(ax,'A  Donor-mapped COPD sensitivity','Disease − control coherence (Δ)',(-.13,.205))
forest(ax,F['estimate'].to_numpy(),F['basic_ci_low'].to_numpy(),F['basic_ci_high'].to_numpy(),y-.12,blue,'o','All candidate specimens')
forest(ax,A.estimate.to_numpy(),A.basic_ci_low.to_numpy(),A.basic_ci_high.to_numpy(),y+.12,teal,'s','Mapped donors')
ax.legend(loc='lower center',bbox_to_anchor=(.5,1.14),ncol=2,frameon=False)
ax=axs[0,1];ax.set_title('B  Closest consensus WGCNA module',loc='left',pad=10)
for j,(power,color) in enumerate([(12,blue),(6,orange)]):
 b=B[B.power==power].set_index('mlcla_core').loc[mods]
 ax.barh(y+(-.17 if j==0 else .17),b.jaccard,height=.29,color=color,label=f'Power {power}')
 for yi,v in zip(y+(-.17 if j==0 else .17),b.jaccard):ax.text(v+.017,yi,f'{v:.3f}',va='center',fontsize=9)
ax.set_yticks(y,labels);ax.set_ylim(3.55,-.55);ax.set_xlim(0,1);ax.set_xlabel('Jaccard similarity');ax.grid(axis='x',color=light,lw=.7);ax.set_axisbelow(True)
ax.legend(loc='lower center',bbox_to_anchor=(.5,1.14),ncol=2,frameon=False)
for ax,co,title in [(axs[1,0],'GSE103174','C  External COPD coherence'),(axs[1,1],'GSE31210','D  External LUAD coherence')]:
 setup(ax,title,'MLCLA − matched WGCNA mean ρ',(-.125,.19))
 for j,(power,color,marker) in enumerate([(12,blue,'o'),(6,orange,'s')]):
  c=C[(C.cohort==co)&(C.power==power)].set_index('mlcla_module').loc[labels]
  forest(ax,c.difference.to_numpy(),c.pointwise_percentile_lower.to_numpy(),c.pointwise_percentile_upper.to_numpy(),y+(-.12 if j==0 else .12),color,marker,f'Power {power}')
 ax.legend(loc='lower center',bbox_to_anchor=(.5,-.35),ncol=2,frameon=False)
fig.savefig(OUT/'Figure_09_Donor_Mapping_and_WGCNA.png',dpi=600,facecolor='white')
fig.savefig(OUT/'Figure_09_Donor_Mapping_and_WGCNA.pdf',facecolor='white')
plt.close(fig)
