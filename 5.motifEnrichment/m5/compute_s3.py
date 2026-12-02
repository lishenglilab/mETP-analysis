from m5_freeze_io import *
from importlib.util import find_spec

sources=[]
b='M1B2B';c='M1B2C';d='M3D';a='M1B2A'
def src(stage,name):
 return accept(stage,name,sources)
for stage,docs in {
 b:['M1B2B_REPORT.md','M1B2B_STATISTICAL_CONTRACT.md','M1B2B_STATISTICAL_CONTRACT_ADDENDUM.md','M1B2B_FINAL_VALIDATION.json',
    'results/M1B2B_CLAIM_IMPACT.tsv','results/M1B2B_FIGURE_MANIFEST_FINAL.tsv','results/M1B2B_PROVISIONAL_S3_FULL.tsv.gz',
    'results/M1B2B_HYPOTHESIS_LEDGER.tsv','M1B2B_FEATURE_MAPPING.tsv','M1B2B_HISTORICAL_METHOD_PROVENANCE.tsv'],
 c:['M1B2C_REPORT.md','M1B2C_STATISTICAL_CONTRACT.md','M1B2C_FINAL_VALIDATION.json','results/M1B2C_CLAIM_IMPACT.tsv',
    'results/M1B2C_FIGURE_MANIFEST.tsv','results/M1B2C_HYPOTHESIS_LEDGER.tsv','results/M1B2C_OVERLAP_SUMMARY.tsv'],
 d:['M3D_REPORT.md','M3D_FINAL_VALIDATION.json','checkpoints/M3D_CANDIDATES_FROZEN.json'],
}.items():
 for rel in docs: src(stage,rel)
patched=src(b,'inputs/historical/002f0a86f6__Supplementary_Table_Sx_full_mouse_specific_motif_enrichment.PATCHED.tsv')
old=read(patched)
assert len(old)==3045
ck=json.loads(src(c,'cluster_checkpoints/CONCORDANCE_REPAIR_SUCCESS.json').read_text())
concordance=src(c,'results/M1B2C_CANDIDATE_CONCORDANCE.tsv')
wide=read(concordance)
assert len(wide)==718 and sha(concordance) in json.dumps(ck)
bf=src(b,'results/M1B2B_PRIMARY_ALL_LEVELS.tsv.gz')
sf=src(c,'results/M1B2C_SINGLE_SITE_FISHER.tsv.gz')
F1=read(bf)
assert F1[['cohort','policy','stratum','analysis']].eq(['corrected-expanded','complete_component','global','region']).all().all()
F1=F1[~F1.database_namespace.eq('POOLED_crossDB')].copy()
F2=read(sf)
F2=F2[F2.stratum.eq('global_rank_eligible')].copy()
assert F2.policy.eq('complete_component').all() and len(F2)==1436
assert not F2.database_namespace.eq('POOLED_crossDB').any()
assert F1.result_row_id.is_unique and F2.result_row_id.is_unique
C=read(src(d,'results/M3D_M1_PRIMARY_CANDIDATES.tsv'))
C['context']=C.contrast_id+np.where(C['rank'].gt(0),'r'+C['rank'].astype(str),'')
C['q_for_s10']=C.M1_global_q
bmain=F1[~F1.contrast_id.isin(['C1','C2'])].copy()
paired=F1[F1.contrast_id.isin(['C1','C2'])].copy()
kf=['contrast_id','database_namespace','mapping_scheme','feature_level','feature_id','feature_index']
for r in [1,2]:
 t=wide.set_index(kf).sort_index()
 v=F2[F2['rank'].eq(r)].set_index(kf).sort_index()
 assert v.index.equals(t.index)
 assert np.array_equal(v.selected_joint_four_ranks,t[f'rank{r}_selected_joint_four_ranks'])
 assert np.array_equal(v.result_row_id,t[f'rank{r}_result_row_id'])
 assert np.allclose(v.Fisher_q_joint_four_ranks,t[f'rank{r}_Fisher_q_joint_four_ranks'],rtol=0,atol=2e-16,equal_nan=True)
 assert not t[f'rank{r}_adjusted_strand_illustrative_adjusted_support_joint_four_ranks'].any()
pair=paired[paired.feature_level.eq('rbp_gene')&paired.selected_provisional_plot].groupby('contrast_id').feature_id.nunique()
assert pair.to_dict()=={'C1':52,'C2':57}

bm=read(src(b,'results/M1B2B_ADJUSTED_LOGISTIC.tsv.gz'))
bm=bm[bm.cohort.eq('corrected-expanded')&bm.policy.eq('complete_component')&~bm.database_namespace.eq('POOLED_crossDB')].copy()
sm=read(src(c,'results/M1B2C_SITE_ADJUSTED_LOGISTIC.tsv.gz'))
assert not bm.feature_level.eq('motif_id').any() and not sm.feature_level.eq('motif_id').any()
smain=sm[sm.model_variant.eq('adjusted_strand')].copy()
assert not smain.illustrative_adjusted_support_joint_four_ranks.any()
mhash=sha(path(c)/'results/M1B2C_SITE_ADJUSTED_LOGISTIC.tsv.gz')
# The main C1/C2 adjusted statistics have a distinct estimator and source q family.
sc=['contrast_id','rank','feature_index','result_row_id','model_status','log2_adjusted_OR','adjusted_q_joint_four_ranks','illustrative_adjusted_support_joint_four_ranks']
colmap={'result_row_id':'full_adjusted_result_row_id','model_status':'full_adjusted_model_status',
        'log2_adjusted_OR':'full_log2_adjusted_OR','adjusted_q_joint_four_ranks':'full_adjusted_q_broader_run'}
F2=F2.merge(smain[sc].rename(columns=colmap),on=['contrast_id','rank','feature_index'],how='left',validate='one_to_one')

BASE_COLS=['feature_index','database_namespace','mapping_scheme','feature_level','feature_id']
def adapt(fr,stage,old_paired=False):
 x=fr.copy()
 is_rank=stage==c
 if not is_rank:x['rank']=0
 x['context']=x.contrast_id+np.where(x['rank'].gt(0),'r'+x['rank'].astype(str),'')
 if old_paired:x['context']=x['contrast_id']+'_paired_OR'
 x['source_stage']=stage
 x['source_table_path']=str(sf if is_rank else bf)
 x['source_table_sha256']=sha(sf if is_rank else bf)
 x['selected_flag_source']='selected_joint_four_ranks' if is_rank else 'selected_provisional_plot'
 x['shortlist_selected']=x[x.selected_flag_source.iat[0]]
 if is_rank:
  x['Fisher_q_within_context']=x.Fisher_q_within_rank
  x['Fisher_q_within_context_family_id']=x.Fisher_q_within_rank_family_id
  x['Fisher_q_broader']=x.Fisher_q_joint_four_ranks
  x['Fisher_q_broader_family_id']=x.Fisher_q_joint_four_ranks_family_id
  x['positive_excluded']=x.positive_incomplete_excluded
  x['positive_absent']=x.b
  x['background_absent']=x.d
  x['background_excluded']=x.background_incomplete_excluded
  x['positive_universe_total']=x.positive_universe_before_feature_eligibility
  x['background_universe_total']=x.background_universe_before_feature_eligibility
  x['positive_partial_eligible_positive']=x.positive_partial_hit_excluded
  x['background_partial_eligible_positive']=x.background_partial_hit_excluded
  x['positive_unknown']=x.positive_unknown_nohit
  x['background_unknown']=x.background_unknown_nohit
  x['source_candidate_class']=np.where(x.shortlist_selected,'joint_four_rank_selected','not_selected')
  x['adjusted_support_scope']='rank-specific full-data strand model; joint 4-rank BH'
  x['q_scope_for_selection']='joint_four_ranks'
  x['q_for_selection']=x.Fisher_q_broader
  x['family_id_for_selection']=x.Fisher_q_broader_family_id
  x['analysis_run_group']='C1/C2 ranks jointly'
 else:
  x['Fisher_q_within_context']=x.fisher_q_within_database_contrast
  x['Fisher_q_within_context_family_id']=x.fisher_q_within_database_contrast_family_id
  x['Fisher_q_broader']=x.fisher_q_broader_run
  x['Fisher_q_broader_family_id']=x.fisher_q_broader_run_family_id
  x['source_candidate_class']=x.candidate_class
  x['adjusted_support_scope']='B1 or D1–D7 gene/family full-data attachment where available'
  x['analysis_run_group']=x.test_family_run
  phase4=x.contrast_id.str.startswith('D')
  x['q_scope_for_selection']=np.where(phase4,'broader_D_run','within_DB_contrast')
  x['q_for_selection']=np.where(phase4,x.Fisher_q_broader,x.Fisher_q_within_context)
  x['family_id_for_selection']=np.where(phase4,x.Fisher_q_broader_family_id,x.Fisher_q_within_context_family_id)
  x['illustrative_adjusted_support_joint_four_ranks']=None
 x['source_result_row_id']=x.result_row_id
 x['adjusted_model_status']=x.full_adjusted_model_status.fillna('NOT_RUN_FOR_THIS_CONTEXT')
 x.loc[x.feature_level.eq('motif_id'),'adjusted_model_status']='NOT_APPLICABLE_MOTIF_ID_NO_REGRESSION'
 x.loc[x.feature_level.eq('motif_id'),'adjusted_support_scope']='NOT_APPLICABLE_MOTIF_ID_NO_REGRESSION'
 for k in ['event_collapsed_support','event_collapsed_result_row_id','event_collapsed_q_broader_run','event_collapsed_plot_log2OR']:
  if k not in x:x[k]=None
 x['evaluation_status']=np.select([x.fisher_p.isna(),x.zero_both_groups],['UNAVAILABLE_FISHER','EVALUATED_ZERO_HITS_BOTH_ROLES'],
                                 default='EVALUATED')
 col=['context','contrast_id','rank',*BASE_COLS,'cohort','policy','stratum','analysis','analysis_run_group',
      'positive_universe_total','background_universe_total','positive_total','background_total','positive_present','positive_absent',
      'background_present','background_absent','positive_excluded','background_excluded','positive_unknown','background_unknown',
      'positive_partial_eligible_positive','background_partial_eligible_positive','odds_ratio_raw','haldane_log2OR','plot_log2OR','fisher_p',
      'Fisher_q_within_context','Fisher_q_within_context_family_id','Fisher_q_broader','Fisher_q_broader_family_id',
      'q_for_selection','family_id_for_selection','q_scope_for_selection','shortlist_selected','selected_flag_source','source_candidate_class',
      'fisher_status','evaluation_status','zero_both_groups','p_underflow_double',
      'event_collapsed_support','event_collapsed_result_row_id','event_collapsed_q_broader_run','event_collapsed_plot_log2OR',
      'adjusted_model_status','full_adjusted_result_row_id','full_log2_adjusted_OR','full_adjusted_q_broader_run',
      'illustrative_adjusted_support_joint_four_ranks','adjusted_support_scope','source_stage','source_result_row_id','source_table_path','source_table_sha256']
 return x[col]
G=pd.concat([adapt(bmain,b),adapt(F2,c)],ignore_index=True).merge(CTX,on='context',validate='many_to_one')
G['context_order']=G.context.map({x:i for i,x in enumerate(ORDER)})
G=G.sort_values(['context_order','feature_level','database_namespace','feature_id'],ignore_index=True)
assert G.context.nunique()==16 and G.source_result_row_id.is_unique
for k in ['positive','background']:
 assert (G[k+'_total']==G[k+'_present']+G[k+'_absent']).all()
 assert (G[k+'_universe_total']==G[k+'_total']+G[k+'_excluded']).all()
S=G[G.feature_level.eq('motif_id')].copy()
assert len(S)==4144 and S.groupby('context').size().eq(259).all()
assert S.groupby(['context','database_namespace']).size().unstack().eq([12,247]).all().all()
assert S.adjusted_model_status.eq('NOT_APPLICABLE_MOTIF_ID_NO_REGRESSION').all()
assert S[['full_adjusted_result_row_id','full_log2_adjusted_OR','full_adjusted_q_broader_run']].isna().all().all()
Q=G[G.shortlist_selected].set_index('source_result_row_id')
lookup=C.set_index('source_result_row_id')
assert set(Q.index)==set(lookup.index) and len(Q)==105
v=lookup.loc[Q.index]
for o,t in [('context','context'),('feature_index','feature_index'),('feature_id','feature_id'),('database_namespace','database_namespace'),
            ('q_for_selection','M1_global_q'),('fisher_p','M1_global_Fisher_p'),('haldane_log2OR','M1_global_log2OR'),
            ('source_table_sha256','source_sha256')]:
 assert np.array_equal(Q[o],v[t]),(o,t)
paired_full=adapt(paired,b,True)
assert len(paired_full[paired_full.feature_level.eq('motif_id')])==518
assert not bm.duplicated('result_row_id').any() and not sm.duplicated('result_row_id').any()
bm['publication_role']='SUPPORTING_GLOBAL_ADJUSTMENT_EXACT_SOURCE'
sm['publication_role']='SUPPORTING_RANK_SENSITIVITY_EXACT_SOURCE'
bm['source_table_sha256']=sha(path(b)/'results/M1B2B_ADJUSTED_LOGISTIC.tsv.gz')
sm['source_table_sha256']=mhash
out=[write(R/'M5_S3_CORRECTED.tsv',S),
     write(R/'M5_S3_PAIRED_OR_SENSITIVITY.tsv',paired_full[paired_full.feature_level.eq('motif_id')]),
     write(R/'M5_S3_PAIRED_OR_GENE_FAMILY.tsv',paired_full[~paired_full.feature_level.eq('motif_id')]),
     write(R/'M5_S3_GENE_FAMILY_DOMAIN.tsv',G[~G.feature_level.eq('motif_id')]),
     write(R/'M5_S3_ADJUSTED_B2B.tsv.gz',bm),write(R/'M5_S3_ADJUSTED_B2C.tsv.gz',sm),
     write(R/('M5_GLOBAL_ALL_FEATURES.parquet' if find_spec('pyarrow') else 'M5_GLOBAL_ALL_FEATURES.tsv.gz'),G),write(R/'M5_GLOBAL_SELECTED.tsv',Q.reset_index()),
     write(R/'M5_M1_CANDIDATE_SOURCE_KEYS.tsv',C)]
section=[]
for context,x in G.groupby('context',sort=False):
 for lev,y in x.groupby('feature_level'):
  z=y[y.shortlist_selected]
  section.append({'context':context,'feature_level':lev,'hypotheses':len(y),'evaluated':int(y.fisher_p.notna().sum()),
                  'unavailable':int(y.fisher_p.isna().sum()),'zero_both':int(y.zero_both_groups.sum()),
                  'selected_DB_feature_records':len(z),'selected_unique_display_names':z.feature_id.nunique(),
                  'selection_rows':';'.join(z.source_result_row_id)})
qc=pd.DataFrame(section)
n=qc.pivot(index='context',columns='feature_level',values='selected_DB_feature_records').reindex(ORDER)
expected={'C1r1':[4,2,1],'C1r2':[10,2,1],'C2r1':[10,10,3],'D4':[5,3,2],'D5':[23,19,3],'D7':[5,2,0]}
assert n[LEVELS].values.tolist()==[expected.get(k,[0,0,0]) for k in ORDER]
assert n[LEVELS].sum().tolist()==[57,38,10]
out.append(write(R/'M5_SELECTION_RECONCILIATION.tsv',qc))
out.append(write(P/'S10_A_COUNTS.tsv',qc.drop(columns='selection_rows').merge(CTX,on='context',validate='many_to_one')))
for lev,nm in [('rbp_family','S10_B_FAMILY_DOMAIN.tsv'),('rbp_gene','S10_D_GENES.tsv'),('motif_id','S10_E_MOTIFS.tsv')]:
 y=G[G.feature_level.eq(lev)]
 # Rows appear in heat maps only if any context was selected; all 16 cell states are retained.
 hit=y[y.shortlist_selected].feature_index.unique()
 sub=y[y.feature_index.isin(hit)].copy()
 # A feature scheme can be prespecified for one run family only; materialize absence explicitly.
 grid=pd.MultiIndex.from_product([hit,ORDER],names=['feature_index','context']).to_frame(index=False)
 vals=grid.merge(sub,on=['feature_index','context'],how='left',validate='one_to_one',suffixes=('','_src'))
 for col in ['feature_id','database_namespace','mapping_scheme','feature_level']:
  names=y.drop_duplicates('feature_index').set_index('feature_index')[col]
  vals[col]=vals.feature_index.map(names)
 vals['panel_cell_status']=np.select([vals.source_result_row_id.isna(),vals.fisher_p.isna(),vals.shortlist_selected.eq(True)],
    ['NOT_EVALUATED_FEATURE_SCHEME','UNAVAILABLE_FISHER','SELECTED'],default='EVALUATED_NOT_SELECTED')
 if lev=='rbp_gene':vals=vals[vals.panel_cell_status.eq('SELECTED')].copy()
 out.append(write(P/nm,vals))
q=Q.reset_index()
gene=q[q.feature_level.eq('rbp_gene')]
recurrence=gene.groupby('feature_id').agg(canonical_contrasts=('context','nunique'),DB_context_rows=('context','size'),
  ASE_types=('ASE_type','nunique'),contrast_keys=('context',lambda x:';'.join(k for k in ORDER if k in set(x))),
  source_result_rows=('source_result_row_id',lambda x:';'.join(sorted(set(x))))).reset_index().sort_values(['canonical_contrasts','feature_id'],ascending=[False,True])
out.append(write(P/'S10_C_GENE_RECURRENCE.tsv',recurrence))
featuremap=read(path(b)/'M1B2B_FEATURE_MAPPING.tsv')
out.append(write(R/'M5_GLOBAL_SELECTED_FEATURE_COMPONENTS.tsv',featuremap[featuremap.feature_index.isin(Q.feature_index)]))
finish('GLOBAL_FREEZE',out,sources,feature_contexts=len(G),motif_rows=len(S),selected=len(Q),
 selected_levels=[57,38,10],contexts=ORDER,unique_independent_PWM=int(Q.loc[Q.feature_level.eq('motif_id'),'feature_index'].nunique()),
 unique_composites=int(Q.loc[~Q.feature_level.eq('motif_id'),'feature_index'].nunique()),
 paired_gene_symbols=pair.to_dict(),current_rank_concordance=len(wide),historical_PATCHED_rows=len(old))
