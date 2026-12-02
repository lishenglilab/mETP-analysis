import argparse
import csv
from pathlib import Path
parser = argparse.ArgumentParser(description="Render the C3.11 two-source S21 panels from the verified count tables.")
for name in ("digest_counts", "hsp_bins", "panel_a_proof", "output_dir"):
    parser.add_argument(name,type=Path)
args=parser.parse_args()
import hashlib
identity={"digest_counts":"6b6df1cbf43c465915e5ff6ce673188b5362391d6f429cdd15e32b8edbd5d606",
          "hsp_bins":"a823a2ce63b9c7e55bcb2a8b6ba41fdbd73abdc6c81dbf5aa197d0c86fbdd0f4",
          "panel_a_proof":"d87f3c6e764326c564abf5378a2347a120cba4a90b97a55ce02da4713d311881"}
for key,digest in identity.items():
    path=getattr(args,key)
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
        parser.error(f"Missing or mismatched C3.11 input: {key}")
D=args.output_dir
D.mkdir(parents=True,exist_ok=False)
(D/"S21A.pdf").write_bytes(args.panel_a_proof.read_bytes())
BINS=["No qualifying alignment"]+[f"[{n}%,{n+10}%)" for n in range(0,90,10)]+["[90%,100%]"]
def read(path):
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Ellipse

MM=25.4;COLORS={'R1':'#E69F00','R2':'#0072B2'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'path','axes.linewidth':.6,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.5,'ytick.major.size':2.5,'text.color':'#161616','axes.labelcolor':'#161616','xtick.color':'#161616','ytick.color':'#161616','savefig.facecolor':'white','figure.facecolor':'white','svg.hashsalt':'C3.11-fixed-20261119'})
A={r['region']:int(r['count']) for r in read(args.digest_counts)}
B=read(args.hsp_bins)
manifests=[]
def figtext(fig,box,x,y,text,**kw):
 W,H=fig.get_size_inches()*MM;l,b,w,h=box
 return fig.text((l+x*w)/W,(b+y*h)/H,text,**kw)
def axis(fig,box,rect):
 W,H=fig.get_size_inches()*MM;l,b,w,h=box;x,y,ww,hh=rect
 return fig.add_axes([(l+x*w)/W,(b+y*h)/H,ww*w/W,hh*h/H])
def heading(fig,box,letter,title):
 figtext(fig,box,.018,.965,letter,ha='left',va='top',fontsize=11,fontweight='bold')
 figtext(fig,box,.070,.961,title,ha='left',va='top',fontsize=9,fontweight='bold')
def draw_A(fig,box):
 heading(fig,box,'A','Post-search reference digest compatibility')
 ax=axis(fig,box,[.02,.025,.96,.86]);ax.set_xlim(0,174);ax.set_ylim(0,70);ax.axis('off')
 ax.add_patch(Rectangle((2,15),170,49,facecolor='#fbfbfb',edgecolor='#353535',linewidth=.8,gid='original_PD_universe_rectangle'))
 ax.text(7,59,'Original Search-C PD tdORF-only peptides (n = 5,506)',ha='left',va='center',fontsize=8.1,fontweight='medium',gid='PD_universe_label')
 ax.add_patch(Ellipse((65,39),62,29,facecolor=COLORS['R1'],edgecolor=COLORS['R1'],alpha=.40,lw=1,gid='R1_theoretical_digest_subset'))
 ax.add_patch(Ellipse((107,39),84,34,facecolor=COLORS['R2'],edgecolor=COLORS['R2'],alpha=.32,lw=1,gid='R2_theoretical_digest_subset'))
 for key,x,label in [('R1_only',49,'R1 only'),('R1_and_R2',82,'Both'),('R2_only',122,'R2 only')]:
  ax.text(x,44.5,label,ha='center',va='center',fontsize=7.4,gid='A_region_label_'+key)
  ax.text(x,37.5,f'{A[key]:,}',ha='center',va='center',fontsize=12,fontweight='bold',gid='A_region_count_'+key)
 ax.text(18,29,'Neither',ha='center',va='center',fontsize=7.4,gid='A_region_label_neither')
 ax.text(18,23,f'{A["neither"]:,}',ha='center',va='center',fontsize=12,fontweight='bold',gid='A_region_count_neither')
 ax.text(168,18,'Schematic; areas not proportional',ha='right',va='center',fontsize=6.8,color='#4c4c4c',gid='A_area_disclaimer')
 ax.text(6,10.9,'Neither: not digest-compatible with R1 or R2',ha='left',va='center',fontsize=7.2,gid='A_neither_definition')
 ax.add_patch(Rectangle((6,3),2.4,2.4,facecolor=COLORS['R1'],edgecolor='none'))
 ax.text(10.3,4.2,'R1: Swiss-Prot alternative isoforms (n = 223)',ha='left',va='center',fontsize=7.2,gid='A_R1_source_total')
 ax.add_patch(Rectangle((111,3),2.4,2.4,facecolor=COLORS['R2'],edgecolor='none'))
 ax.text(115.3,4.2,'R2: TrEMBL (n = 1,897)',ha='left',va='center',fontsize=7.2,gid='A_R2_source_total')
 return ax
def draw_B(fig,box):
 heading(fig,box,'B','BLASTP-based tdORF master sequence overlap with R1/R2')
 figtext(fig,box,.137,.886,'5,127 original master groups per source',ha='left',va='center',fontsize=7.2)
 ax=axis(fig,box,[.137,.325,.835,.505]);xs=[0]+[1.55+j for j in range(10)];ax.axvspan(-.57,.57,color='#f5f5f5',zorder=0);ax.axvline(.84,color='#a5a5a5',lw=.55,ls=(0,(2,2)),zorder=0)
 for s,offset in [('R1',-.19),('R2',.19)]:
  values=[next(int(r['count']) for r in B if r['source']==s and r['bin']==b) for b in BINS]
  bars=ax.bar([x+offset for x in xs],values,width=.34,color=COLORS[s],edgecolor='#333333',linewidth=.35,label=s+(': Swiss-Prot alternative isoforms' if s=='R1' else ': TrEMBL'),zorder=3)
  for k,(bar,v) in enumerate(zip(bars,values)):
   counterpart=next(int(r['count']) for r in B if r['source']!=s and r['bin']==BINS[k]);stagger=s=='R2' and v>0 and abs(v-counterpart)<200;padding=13 if stagger else 3;label_y=max(v,counterpart) if stagger else v
   bar.set_gid('B_bar_'+s+'_'+str(k));text=ax.annotate(f'{v:,}',(bar.get_x()+bar.get_width()/2,label_y),xytext=(0,padding),textcoords='offset points',ha='center',va='bottom',fontsize=6.9,clip_on=False);text.set_gid('B_count_'+s+'_'+str(k))
 ax.set_xlim(-.63,11.13);ax.set_ylim(0,3800);ax.set_yticks([0,1000,2000,3000],['0','1,000','2,000','3,000']);ax.tick_params(axis='y',labelsize=7.2);ax.set_xticks(xs,['No qualifying\nalignment']+BINS[1:],rotation=55,ha='right',rotation_mode='anchor',fontsize=7.1);ax.tick_params(axis='x',pad=3)
 ax.set_ylabel('Number of original PD tdORF\nmaster protein groups',fontsize=8,labelpad=7);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='#d6d6d6',lw=.45,zorder=0);ax.set_axisbelow(True)
 ax.legend(frameon=False,loc='upper right',bbox_to_anchor=(1.005,1.18),fontsize=7.1,handlelength=1.1,handletextpad=.5,borderaxespad=0,labelspacing=.35)
 figtext(fig,box,.56,.075,'T-length-normalized matched-residue fraction',ha='center',va='center',fontsize=8)
 return ax
def save(fig,stem,panel,width,height):
 fig.canvas.draw();renderer=fig.canvas.get_renderer();texts=[];bars=[];patches=[]
 for artist in fig.findobj():
  gid=artist.get_gid() if hasattr(artist,'get_gid') else None
  if isinstance(artist,matplotlib.text.Text) and artist.get_visible() and artist.get_text():
   bb=artist.get_window_extent(renderer);texts.append(dict(text=artist.get_text(),gid=gid,fontsize_pt=artist.get_fontsize(),bbox_figure_fraction=[bb.x0/fig.bbox.width,bb.y0/fig.bbox.height,bb.x1/fig.bbox.width,bb.y1/fig.bbox.height]))
  if gid and gid.startswith('B_bar_'):
   bars.append(dict(gid=gid,height=int(artist.get_height()),facecolor_RGBA=list(map(float,artist.get_facecolor()))))
  if gid in ['original_PD_universe_rectangle','R1_theoretical_digest_subset','R2_theoretical_digest_subset']:
   bb=artist.get_window_extent(renderer);patches.append(dict(gid=gid,bbox_figure_fraction=[bb.x0/fig.bbox.width,bb.y0/fig.bbox.height,bb.x1/fig.bbox.width,bb.y1/fig.bbox.height]))
 assert all(min(t['bbox_figure_fraction'][:2])>=-.001 and max(t['bbox_figure_fraction'][2:])<=1.001 for t in texts),('CROPPED_TEXT',stem,[t for t in texts if min(t['bbox_figure_fraction'][:2])<-.001 or max(t['bbox_figure_fraction'][2:])>1.001])
 for ext in ['pdf','svg','png']:
  path=D/(stem+'.'+ext);fig.savefig(path,dpi=600,metadata={'Title':panel,'Creator':'C3.11 frozen-data BLASTP scientific plotting','CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else None)
 manifests.append(dict(production='NEW_C311_FROZEN_DATA_DRAW',stem=stem,panel=panel,width_mm=width,height_mm=height,PNG_dpi=600,fonts='DejaVu Sans; subset-embedded TrueType PDF; outlined-glyph SVG',colors=COLORS,all_text=texts,bars=bars,subset_and_universe_bounds=patches,axes=[dict(xscale=ax.get_xscale(),yscale=ax.get_yscale(),ylim=list(ax.get_ylim()),xticks=list(map(float,ax.get_xticks())),xticklabels=[t.get_text() for t in ax.get_xticklabels()]) for ax in fig.axes]))
 plt.close(fig)
fig=plt.figure(figsize=(178/MM,109/MM));draw_B(fig,(0,0,178,109));save(fig,'S21B','B',178,109)
fig=plt.figure(figsize=(178/MM,185/MM));draw_A(fig,(0,109,178,76));draw_B(fig,(0,0,178,109));save(fig,'S21_AB','A/B stacked; recommended 178-mm print-size composition',178,185)
