import numpy as np,pandas as pd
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
BANDS=['HIGH_COVERAGE','LIMITED_COVERAGE','LIMITED_INTERTISSUE_SPLICE_CHOICE','SINGLE_TISSUE_QUANTIFIABLE_ASE']
LEVELS=['motif_id','rbp_gene','rbp_family']

ORDER = CTX.context.tolist()

def read(p, **kwargs):
 return pd.read_csv(p,sep="\t",float_precision="round_trip",**kwargs)
