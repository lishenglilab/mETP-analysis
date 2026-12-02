from m5_context import CTX, LEVELS, ORDER, read
import argparse
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
from matplotlib.ticker import MaxNLocator
from matplotlib.gridspec import GridSpec

parser=argparse.ArgumentParser(description="Render R2 S11 from the corrected M5 source tables.")
parser.add_argument("source_dir",type=Path)
parser.add_argument("output_dir",type=Path)
args=parser.parse_args()
root=args.source_dir
R=root/"results"
P=root/"plot_data"
F=args.output_dir
from plot_source_integrity import verify_sources

try:
    verify_sources(root)
except (ValueError, OSError) as error:
    parser.error(str(error))
F.mkdir(parents=True,exist_ok=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
 'axes.labelcolor':'#1c3240','axes.titlecolor':'#1c3240','text.color':'#19323d','xtick.color':'#334956',
 'ytick.color':'#334956','xtick.major.size':2.5,'ytick.major.size':2,'axes.linewidth':.65,
 'axes.spines.left':True,'axes.spines.bottom':True,'axes.titleweight':'semibold'})
ink='#19323d'; line='#dae1e5'; soft='#f3f5f6'; teal='#27758a'; orange='#ac5a33'; olive='#517650'; mauve='#704984'
lev_colors={'motif_id':teal,'rbp_gene':orange,'rbp_family':'#7d658d'}
ase_color={'A3':'#246b86','A5':'#3a7b4e','AF':'#bc5d2a','AL':'#72518b'}
lite={'CISBP-RNA':'C','ATtRACT':'A'}
ctx=CTX.set_index('context').short_label.to_dict()
C=read(R/'M5_M1_CANDIDATE_SOURCE_KEYS.tsv')
a=read(P/'S10_A_COUNTS.tsv')
b=read(P/'S10_B_FAMILY_DOMAIN.tsv')
rec=read(P/'S10_C_GENE_RECURRENCE.tsv')
d=read(P/'S10_D_GENES.tsv')
e=read(P/'S10_E_MOTIFS.tsv')
heatmap=mpl.colors.LinearSegmentedColormap.from_list('effects',['#fff2dc','#ebaa71','#b05234','#672024'])
vmax=float(max(b.loc[b.panel_cell_status.eq('SELECTED'),'plot_log2OR'].max(),e.loc[e.panel_cell_status.eq('SELECTED'),'plot_log2OR'].max()))
norm=mpl.colors.Normalize(vmin=.5,vmax=vmax)
asset=[]
geometry=[]
def letter(ax,name,s):
 ax.set_title(name+'   '+s,loc='left',fontsize=11,pad=8)

def savefig(fig,name,dpi=220):
 fig.canvas.draw()
 for ext in ['pdf','png']:
  p=F/(name+'.'+ext)
  fig.savefig(p,dpi=dpi,facecolor='white')
  asset.append(p)
 geometry.append((name,fig.get_figwidth(),fig.get_figheight(),len(fig.axes)))
 plt.close(fig)

def grid_x(ax):
 ax.set_axisbelow(True)
 ax.grid(axis='x',color=line,lw=.55)

def gene_name(x):
 return x[0]+(' '+x[1] if x[1] else '')

def draw_a(ax):
 y=np.arange(16)
 left=np.zeros(16)
 for lev,name in zip(LEVELS,['PWM ID','RBP gene (by database)','Family / domain']):
  n=a[a.feature_level.eq(lev)].set_index('context').loc[ORDER,'selected_DB_feature_records'].to_numpy()
  ax.barh(y,n,left=left,height=.66,color=lev_colors[lev],label=name)
  left+=n
 na=a.groupby('context').unavailable.sum().reindex(ORDER).to_numpy()
 for j,(v,u) in enumerate(zip(left,na)):
  ax.text(v+.45,j,str(int(v)) if not u else f'{int(v)}  ·  {u} unavailable',va='center',fontsize=8)
 ax.set(yticks=y,yticklabels=[ctx[k] for k in ORDER],ylim=(15.6,-.65),xlim=(0,max(left)*1.19),xlabel='Selected feature × contrast records')
 ax.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=6))
 grid_x(ax)
 ax.legend(loc='lower right',fontsize=7.3,frameon=False)
 letter(ax,'A','Candidate counts across 16 contrasts')

def draw_heat(ax,data,label,t,sizes=8,rot=52):
 selected=data[data.panel_cell_status.eq('SELECTED')]
 keys=selected[['database_namespace','mapping_scheme','feature_id','feature_index']].drop_duplicates()
 keys=keys.sort_values(['mapping_scheme','database_namespace','feature_id'] if label=='B' else ['database_namespace','feature_id'])
 ys=keys.feature_index.tolist()
 indexed=data.set_index(['feature_index','context'])
 matrix=indexed.plot_log2OR.unstack('context').loc[ys,ORDER].to_numpy()
 status=indexed.panel_cell_status.unstack('context').loc[ys,ORDER].to_numpy()
 colors=np.full((*matrix.shape,4),mpl.colors.to_rgba('#f0f3f4'))
 colors[status=='NOT_EVALUATED_FEATURE_SCHEME']=mpl.colors.to_rgba('#fff')
 colors[status=='UNAVAILABLE_FISHER']=mpl.colors.to_rgba('#c3cacf')
 yes=status=='SELECTED'
 colors[yes]=heatmap(norm(matrix[yes]))
 ax.imshow(colors,aspect='auto',interpolation='none')
 for yy,xx in zip(*np.where(status=='NOT_EVALUATED_FEATURE_SCHEME')):
  ax.add_patch(Rectangle((xx-.5,yy-.5),1,1,fc='none',ec='#cbd2d7',hatch='///',lw=.0))
 for yy,xx in zip(*np.where(yes)):
  if label=='B':
   x=matrix[yy,xx]
   ax.text(xx,yy,f'{x:.2f}',ha='center',va='center',color='white' if norm(x)>.55 else ink,fontsize=7.2)
 for ix in range(len(ys)+1):ax.axhline(ix-.5,lw=.5,color='white')
 for ix in range(17):ax.axvline(ix-.5,lw=.65,color='white')
 if label=='B':
  labs=[f"{k.feature_id} · {lite[k.database_namespace]} · {'family' if k.mapping_scheme=='phase1_curated' else 'domain'}" for k in keys.itertuples()]
 else:
  labs=keys.feature_id.tolist()
 ax.set_xticks(range(16)); ax.set_xticklabels([ctx[k] for k in ORDER],rotation=rot,ha='right',fontsize=sizes)
 ax.set_yticks(range(len(ys))); ax.set_yticklabels(labs,fontsize=sizes)
 ax.tick_params(length=0)
 for s in ax.spines.values():s.set_visible(False)
 letter(ax,label,t)
 return keys

def draw_c(ax):
 m=rec[rec.canonical_contrasts.gt(1)]
 # The recurrence panel focuses on repeated support. The complete one-contrast list remains in the data.
 y=np.arange(len(m))
 ax.hlines(y,1,m.canonical_contrasts,color='#abc3cd',linewidth=2)
 ax.scatter(m.canonical_contrasts,y,s=30,color=teal,edgecolors='white',linewidth=.45,zorder=3)
 ax.set(ylim=(len(m)-.25,-.75),yticks=y,yticklabels=m.feature_id,xlim=(.87,max(4,int(m.canonical_contrasts.max()))+.34),
        xlabel='Distinct selected event–region contrasts')
 ax.xaxis.set_major_locator(MaxNLocator(integer=True))
 ax.text(.02,.02,'Genes with ≥2 contrasts',transform=ax.transAxes,fontsize=7.5,color='#426575')
 grid_x(ax)
 letter(ax,'C','Recurrent RBP gene support')

def qarea(q):
 v=np.asarray(q,float)
 v=np.where(v>0,v,np.nan)
 score=-np.log10(v)
 return 16+12*np.minimum(np.nan_to_num(score,nan=35),35)**.75

def draw_d(fig,spec,assemble=False):
 subs=spec.subgridspec(3,2,height_ratios=[8.2,11.9,21.5],hspace=.57,wspace=.55)
 pairs=[('C1r1','C1r2'),('C2r1','D4'),('D5','D7')]
 axlist=[]
 for j,pair in enumerate(pairs):
  for i,k in enumerate(pair):
   ax=fig.add_subplot(subs[j,i])
   axlist.append(ax)
   x=d[d.context.eq(k)].sort_values(['plot_log2OR','feature_id'])
   genes=x.groupby('feature_id',sort=False).plot_log2OR.max().sort_values().index.tolist()
   Y={k:i for i,k in enumerate(genes)}
   for db,m in x.groupby('database_namespace'):
    mark='o' if db=='CISBP-RNA' else 'D'
    yy=m.feature_id.map(Y).to_numpy()
    shared=m.feature_id.isin(x.loc[x.feature_id.duplicated(keep=False),'feature_id'])
    yy=yy+np.where(shared,.15 if db=='CISBP-RNA' else -.15,0)
    ax.scatter(m.plot_log2OR,yy,s=qarea(m.q_for_selection),color=ase_color[x.ASE_type.iat[0]],
               marker=mark,edgecolors='white',linewidth=.5,alpha=.91,zorder=3)
   ax.set_ylim(-.6,max(len(genes)-.4,1.5))
   ax.set_xlim(.39,float(d.plot_log2OR.max())*1.065)
   ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes,fontsize=7.2 if assemble else 8.4)
   ax.tick_params(axis='x',labelsize=7.4)
   ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
   ax.set_title(ctx[k],loc='left',fontsize=8.6,pad=4)
   ax.axvline(.5,c='#b5c4c9',lw=.8,ls='--')
   grid_x(ax)
   if j==2:ax.set_xlabel('Haldane log₂ OR',fontsize=8)
 return axlist

def legend_heat(fig,rect,below=True):
 cax=fig.add_axes(rect)
 cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=heatmap),cax=cax,orientation='horizontal')
 cb.set_label('Haldane log₂ odds ratio',fontsize=7.7,labelpad=1)
 cb.ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
 cb.ax.tick_params(labelsize=7.0,length=2)
 return cax

def dlegend(fig,anchor):
 mixed=[Line2D([],[],marker=m,ls='',color=ink,markersize=5,label=key) for m,key in [('o','CISBP-RNA'),('D','ATtRACT')]]
 sizes=[Line2D([],[],marker='o',ls='',mfc='#819aa5',mec='none',markersize=np.sqrt(qarea([10.**(-i)])[0]),label=lb)
        for i,lb in [(2,'2'),(10,'10'),(35,'≥35')]]
 fig.legend(handles=mixed+sizes,loc='lower left',bbox_to_anchor=anchor,ncol=5,frameon=False,fontsize=7.1,
            columnspacing=.9,handletextpad=.3)

fig,ax=plt.subplots(figsize=(6.5,5.6));fig.subplots_adjust(.27,.105,.975,.9);draw_a(ax);savefig(fig,'M5_S11_A')
fig,ax=plt.subplots(figsize=(10.2,3.8));fig.subplots_adjust(.18,.32,.978,.86)
draw_heat(ax,b,'B','Selected family and domain features',8.5)
legend_heat(fig,[.80,.12,.17,.03]);fig.text(.18,.114,'Gray: evaluated, not selected  ·  Hatched: feature scheme not tested',fontsize=8)
savefig(fig,'M5_S11_B')
fig,ax=plt.subplots(figsize=(5.6,4.4));fig.subplots_adjust(.28,.145,.965,.87);draw_c(ax);savefig(fig,'M5_S11_C')
fig=plt.figure(figsize=(10.4,7.35)); spec=fig.add_gridspec(1,1,left=.13,right=.97,bottom=.17,top=.86)
draw_d(fig,spec[0]);fig.text(.09,.93,'D   Selected gene-level associations',fontsize=12,weight='semibold')
fig.text(.13,.105,'Points colored by ASE type. Marker sizes show −log₁₀(source Fisher FDR), capped at 35.',fontsize=8)
dlegend(fig,(.122,.035));savefig(fig,'M5_S11_D')
fig,ax=plt.subplots(figsize=(10.1,8.25));fig.subplots_adjust(.27,.155,.98,.919)
draw_heat(ax,e,'E','Database-specific selected PWM IDs',8.3)
legend_heat(fig,[.81,.055,.15,.019]);fig.text(.27,.052,'Gray: evaluated, not selected',fontsize=7.5)
savefig(fig,'M5_S11_E')

fig=plt.figure(figsize=(15.2,15.4))
fig.text(.047,.977,'Supplementary Figure S11  |  RBP motif associations across DRS-defined ASEs',fontsize=17,weight='bold')
ax=fig.add_axes([.127,.704,.387,.23]);draw_a(ax)
ax=fig.add_axes([.665,.704,.28,.23]);draw_c(ax)
ax=fig.add_axes([.127,.521,.813,.138]);draw_heat(ax,b,'B','Selected family and domain features',8)
fig.text(.13,.463,'Light gray: tested, not selected  ·  Hatched: feature scheme not tested  ·  Dark gray: test unavailable',fontsize=8.1)
legend_heat(fig,[.811,.466,.126,.008])
spec=fig.add_gridspec(1,1,left=.14,right=.48,bottom=.079,top=.407)
draw_d(fig,spec[0],True)
fig.text(.104,.438,'D   Selected gene-level associations',fontsize=11,weight='semibold')
fig.text(.14,.039,'Point size  −log₁₀(Fisher FDR), capped at 35',fontsize=7.5)
dlegend(fig,(.134,.012))
ax=fig.add_axes([.64,.084,.30,.323])
draw_heat(ax,e,'E','Database-specific selected PWM IDs',7.35,56)
savefig(fig,'M5_S11_CORRECTED')
