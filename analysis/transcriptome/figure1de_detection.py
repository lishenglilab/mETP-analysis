from pathlib import Path
from collections import Counter
import argparse
import csv
import re
import subprocess
parser = argparse.ArgumentParser(description="Count historical M29 transcript and gene detections as distinct outputs.")
parser.add_argument("tpm", type=Path)
parser.add_argument("gencode_m29",type=Path)
parser.add_argument("output_dir",type=Path)
parser.add_argument("--rscript", default="Rscript")
args=parser.parse_args()
if not args.tpm.is_file() or not args.gencode_m29.is_file():
    parser.error("Both the accepted TPM object and historical M29 GTF are required.")
ref={'gene':{},'transcript':{}}; pat=re.compile(r'(gene_id|transcript_id|gene_type) "([^"]+)"')
for l in args.gencode_m29.open():
    if l.startswith('#'): continue
    a=l.split('\t',8); k=a[2]
    if k not in ref: continue
    m=dict(pat.findall(a[8])); ty=m.get('gene_type',''); ident=m.get(k+'_id','')
    typ='pseudogene' if 'pseudogene' in ty else ('protein_coding' if ty.startswith(('TR_', 'IG_')) or ty in {'TEC','ribozyme'} else (ty if ty in {'protein_coding','lncRNA'} else 'ncRNA'))
    if ident in ref[k] and ref[k][ident]!=typ: raise ValueError('conflicting reference biotype')
    ref[k][ident]=typ
code='''x <- readRDS(commandArgs(TRUE)[1L]);
for (k in c('gene','transcript')) for(p in c('L','S')) {
   d <- x[[k]][[p]]; m <- grepl('^ENSMU',d$ID); id <- d$ID[m]; d <- d[m,-1];
   keep <- Reduce(`|`,lapply(d,function(v) v>.1)); id <- id[which(keep)];
   if(k=='transcript' && p=='L') id <- sub('-[123]$','',sub('_.*$','',id));
   id <- unique(id); writeLines(paste(k,p,id,sep='\\t'));
}'''
r=subprocess.run([args.rscript,'--vanilla','-e',code,str(args.tpm)],capture_output=True,text=True,check=True,timeout=120)
d={}
for line in r.stdout.splitlines():
    k,p,i=line.split('\t'); d.setdefault((k,p),Counter())[ref[k].get(i,'unmatched')]+=1
assert sum(n for cohort,n in d['transcript','L'].items() if cohort!='unmatched') == 38891
assert d['transcript','S']['pseudogene'] == 8925
args.output_dir.mkdir(parents=True,exist_ok=False)
for unit in ('transcript','gene'):
    denominator=Counter(ref[unit].values())
    with (args.output_dir/f"Figure1_{unit}_reference_detection.tsv").open('x',newline='',encoding='utf-8') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow(('platform','gene_biotype','matched','reference','percent'))
        for platform,branch in (('ONT','L'),('Illumina','S')):
            values=d[unit,branch]
            for biotype,n in sorted(denominator.items()):
                writer.writerow((platform,biotype,values[biotype],n,values[biotype]*100/n))
