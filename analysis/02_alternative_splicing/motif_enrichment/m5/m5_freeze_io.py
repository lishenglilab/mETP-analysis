from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os
import numpy as np,pandas as pd

import argparse
parser=argparse.ArgumentParser(description="Assemble M5 S3 and plot-source tables from signed finished B2B/B2C stage archives.")
parser.add_argument("stage_config",type=Path)
parser.add_argument("output_dir",type=Path)
args=parser.parse_args()
CFG=json.loads(args.stage_config.read_text(encoding="utf-8"))
ROOT=args.output_dir
ROOT.mkdir(parents=True,exist_ok=False)
R=ROOT/'results'; P=ROOT/'plot_data'; A=ROOT/'audit'; K=ROOT/'checkpoints'; F=ROOT/'figures'
for directory in (R,P,A,K,F): directory.mkdir()
META=[
 ('B1','SE','SE body','Alternative exon body','Constitutive exon body'),
 ('B2','SE','SE up','Upstream flanking intron','Non-retained intron 3′ end'),
 ('B3','SE','SE down','Downstream flanking intron','Non-retained intron 5′ end'),
 ('C1r1','A3','A3 r1','Acceptor-proximal intron, rank 1','Non-retained intron 3′ end'),
 ('C1r2','A3','A3 r2','Acceptor-proximal intron, rank 2','Non-retained intron 3′ end'),
 ('C2r1','A5','A5 r1','Donor-proximal intron, rank 1','Non-retained intron 5′ end'),
 ('C2r2','A5','A5 r2','Donor-proximal intron, rank 2','Non-retained intron 5′ end'),
 ('C3','RI','RI 5′','Retained intron 5′ end','Non-retained intron 5′ end'),
 ('C4','RI','RI 3′','Retained intron 3′ end','Non-retained intron 3′ end'),
 ('D1','MX','MX body','Mutually exclusive exon bodies','Internal constitutive exon bodies'),
 ('D2','MX','MX up','Upstream flanking intron','Non-retained intron 3′ end'),
 ('D3','MX','MX down','Downstream flanking intron','Non-retained intron 5′ end'),
 ('D4','AF','AF body','Alternative first exon body','Constitutive first exon body'),
 ('D5','AF','AF down','Alternative first exon downstream intron','Non-retained intron 5′ end'),
 ('D6','AL','AL body','Alternative last exon body','Constitutive last exon body'),
 ('D7','AL','AL up','Alternative last exon upstream intron','Non-retained intron 3′ end')]
CTX=pd.DataFrame(META,columns=['context','ASE_type','short_label','region','background'])
ORDER=CTX.context.tolist()
BANDS=['HIGH_COVERAGE','LIMITED_COVERAGE','LIMITED_INTERTISSUE_SPLICE_CHOICE','SINGLE_TISSUE_QUANTIFIABLE_ASE']
LEVELS=['motif_id','rbp_gene','rbp_family']
REGION_TAG={'C1r1':'A3 rank 1','C1r2':'A3 rank 2','C2r1':'A5 rank 1','D4':'AF body · terminal','D5':'AF downstream · terminal','D7':'AL upstream · terminal'}
STATUS=['ELIGIBLE_POSITIVE','ELIGIBLE_NEGATIVE','INCOMPLETE','UNAVAILABLE_UNMAPPED','SOURCE_COHORT_EXCLUDED','AMBIGUITY']

def path(stage):
 root = Path(CFG["stage_dirs"][stage])
 if not root.is_dir(): raise FileNotFoundError(f"Missing signed stage {stage}: {root}")
 return root
def sha(p):
 digest=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda: f.read(1 << 20), b''): digest.update(chunk)
 return digest.hexdigest()
def ident(p):
 p=Path(p); s=p.lstat();return [s.st_ino,s.st_mode,s.st_size,s.st_mtime_ns,s.st_ctime_ns]
def read(p,**kwargs):
 return pd.read_csv(p,sep='\t',float_precision='round_trip',**kwargs)
def write(name,frame):
 p=name if isinstance(name,Path) else R/name
 tmp=p.with_name(p.name+'.tmp')
 if p.suffix=='.parquet':frame.to_parquet(tmp,index=False,compression='zstd')
 else: frame.to_csv(tmp,sep='\t',index=False,na_rep='NA',float_format='%.17g',
                    compression='gzip' if p.suffix=='.gz' else None)
 tmp.replace(p)
 return p
def jsonout(p,d):
 tmp=p.with_suffix(p.suffix+'.tmp')
 tmp.write_text(json.dumps(d,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
 tmp.replace(p)
def now():
 return datetime.now(timezone.utc).isoformat()
def track(p,out,scope,h=None):
 p=Path(p); x=ident(p); have=sha(p)
 assert ident(p)==x and (h is None or have==h),(p,have,h)
 out.append({'path':str(p),'sha256':have,'bytes':p.stat().st_size,'stat':x,'scope':scope})
 return p
def accept(stage,ref,out):
 root=path(stage)
 sums=Path(CFG['stage_manifests'][stage])
 df=read(sums).rename(columns={'path':'relative_path'})
 expect=df.set_index('relative_path').loc[ref,'sha256']
 return track(root/ref,out,stage,expect)
def finish(stage,assets,sources,**metrics):
 jsonout(K/(stage+'.json'),{'status':'PASS','utc':now(),'sources':sources,'metrics':metrics,
                           'outputs':{str(p.relative_to(ROOT)):sha(p) for p in assets}})
 print(stage,metrics,flush=True)
def verified(step):
 d=json.loads((K/(step+'.json')).read_text())
 assert d['status']=='PASS'
 for f,h in d['outputs'].items():assert sha(ROOT/f)==h,f
 return d
