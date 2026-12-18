"""Independent checks for the Dec08 expression/state exploratory revision."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import anndata as ad
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score

ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results/revision';P=ROOT/'provenance'
checks=[]
def check(name,value):
    checks.append({'check':name,'passed':bool(value)})
    assert value,name
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

a=ad.read_h5ad(R/'granulocyte_exploratory_states.h5ad')
raw=ad.read_h5ad(ROOT/'data/processed/fatbody_counts.h5ad')
raw=raw[raw.obs.author_cell_type.eq('Hemocyte_Granulocyte')].copy()
C=a.layers['counts'].tocsr();total=np.asarray(C.sum(axis=1)).ravel()
check('all inherited granulocytes preserved',a.n_obs==3683 and a.obs_names.equals(raw.obs_names))
check('all source genes retained',a.n_vars==19763 and a.var_names.equals(raw.var_names))
check('state raw layer identical to original integer counts',(C!=raw.X).nnz==0)
check('integer count layer',np.all(C.data>=0)&np.equal(C.data,np.floor(C.data)).all())
check('all cells qualify at1000',int(total.min())>=1000)
check('finite shared UMAP coordinates',np.isfinite(a.obsm['X_umap']).all() and a.obsm['X_umap'].shape==(3683,2))
state=a.obs.exploratory_state.astype(str).to_numpy();day=a.obs.day.to_numpy()
n=pd.crosstab(state,day).reindex(columns=[2,7],fill_value=0)
check('three provisional clusters',len(n)==3)
check('complete day/library separation observed',(n.gt(0).sum(axis=1)==1).all())
counts=pd.read_csv(R/'granulocyte_state_day_counts_and_depth.csv')
for row in counts.itertuples():
    m=(state==row.state)&(day==row.day)
    check(f'state count {row.state} day{row.day}',int(m.sum())==row.cells)
    check(f'state captured fraction {row.state} day{row.day}',np.isclose(m.sum()/np.sum(day==row.day),row.fraction_of_day_granulocytes))

sensitivity=pd.read_csv(R/'granulocyte_state_clustering_sensitivity.csv').set_index('comparison')
for name,column in [('resolution_0.3','stability_resolution_0_3'),('resolution_0.5','stability_resolution_0_5'),('seed_17','stability_seed_17')]:
    ari=adjusted_rand_score(a.obs.primary_leiden.astype(str),a.obs[column].astype(str))
    check('independent same-graph ARI '+name,np.isclose(ari,sensitivity.loc[name,'ARI_to_original'],atol=1e-12))
assign=pd.read_csv(R/'granulocyte_state_depth_refit_assignments.csv')
ari=adjusted_rand_score(assign.original_state,assign.depth_refit_cluster)
check('independent exact-depth graph ARI',np.isclose(ari,sensitivity.loc['exact_1000_seed17_refit_graph','ARI_to_original'],atol=1e-12))
association=json.loads((P/'revision_cell_states_associations.json').read_text())
check('independent state-day NMI',np.isclose(normalized_mutual_info_score(state,day),association['state_day_NMI']))
check('association has no p-values',not any('pval' in k.lower() for k in association))

scope=json.loads((P/'revision_cell_states_mixture_scope.json').read_text())
common=n.index[(n[2]>=30)&(n[7]>=30)].tolist()
check('no states meet common-state coverage',common==scope['common_states']==[])
check('state temporal accounting non-estimability retained',not scope['temporal_state_mixture_estimable'] and not scope['unobserved_state_means_imputed'])
estimability=pd.read_csv(R/'granulocyte_state_temporal_mixture_estimability.csv')
check('zero temporal common-state coverage',estimability.day2_coverage.eq(0).all() and estimability.day7_coverage.eq(0).all())
check('unknown state estimates are missing not zero',estimability[['composition_component','within_state_component','fixed_state_log2_ratio']].isna().all().all())

g=pd.read_csv(R/'granulocyte_day7_G2_vs_G1_summary.csv')
draws=pd.read_csv(R/'granulocyte_day7_G2_vs_G1_depth_draws.csv')
for row in g.itertuples():
    j=a.var_names.get_loc(row.gene_id)
    means=[]
    for s in ['G1','G2']:
        m=(state==s)&(day==7)
        x=np.asarray(C[m,j].toarray()).ravel()
        means.append(float(np.mean(x/total[m]*10000)))
    check('independent day7 means '+row.gene_id,np.allclose(means,[row.mean_CP10K_G1,row.mean_CP10K_G2],rtol=1e-12))
    ratio=np.log2((means[1]+1)/(means[0]+1))
    check('independent day7 effect '+row.gene_id,np.isclose(ratio,row.log2_ratio_G2_vs_G1,atol=1e-12))
    d=draws[draws.gene_id.eq(row.gene_id)&draws.method.eq('Exact1000')]
    agreement=float((np.sign(d.log2_ratio_G2_vs_G1)==np.sign(ratio)).mean())
    check('technical direction fraction '+row.gene_id,len(d)==5 and np.isclose(agreement,row.exact1000_direction_agreement))

ma=pd.read_csv(R/'expression_all_gene_effect_landscape.csv.gz')
check('MA unique gene-type observations',not ma.duplicated(['tissue','cell_type','gene_id']).any())
check('MA descriptive highlight rule',np.array_equal(ma.highlight_effect_and_direction,ma.eligible_gene & ma.log2_CPM_ratio_7_vs_2.abs().ge(1)&ma.technically_consistent_candidate))
check('no revision inference columns',not any('pval' in c.lower() or 'padj' in c.lower() or c.lower()=='fdr' for c in ma.columns))
for tissue in ma.tissue.unique():
    baseline=pd.read_csv(ROOT/'results/tables'/f'{tissue}_all_temporal_effects.csv.gz')
    subset=ma[ma.tissue==tissue][['gene_id','cell_type','mean_CPM','log2_CPM_ratio_7_vs_2']].merge(
        baseline[['gene_id','cell_type','CPM_day2','CPM_day7','log2_CPM_ratio_7_vs_2']],on=['gene_id','cell_type'],suffixes=('_revision','_baseline'),validate='one_to_one')
    check('revision preserves baseline effects '+tissue,np.allclose(subset.log2_CPM_ratio_7_vs_2_revision,subset.log2_CPM_ratio_7_vs_2_baseline))
    check('MA ratios independently recomputed '+tissue,np.allclose(np.log2((subset.CPM_day7+1)/(subset.CPM_day2+1)),subset.log2_CPM_ratio_7_vs_2_revision,atol=1e-10))
    check('MA abundance arithmetic '+tissue,np.allclose((subset.CPM_day2+subset.CPM_day7)/2,subset.mean_CPM))
required=['granulocyte_state_umap_main','granulocyte_state_dotplot_main','expression_granulocyte_MA_main','expression_immune_effect_heatmap_main']
for name in required:check('PNG/SVG present '+name,all((R/(name+'.'+ext)).exists() for ext in ['png','svg']))
if (R/'granulocyte_day7_violin_expression.csv.gz').exists():
    v=pd.read_csv(R/'granulocyte_day7_violin_expression.csv.gz')
    vsummary=pd.read_csv(R/'granulocyte_day7_violin_summary.csv')
    check('violin includes all day7 gene-cell observations',len(v)==2554*4 and not v.duplicated(['cell_id','gene_id']).any())
    check('violin retains fixed day7 states',v.day.eq(7).all() and set(v.exploratory_state)=={'G1','G2'})
    ri=a.obs_names.get_indexer(v.cell_id);gi=a.var_names.get_indexer(v.gene_id)
    check('violin cell and gene IDs present',np.all(ri>=0) and np.all(gi>=0))
    original_counts=np.asarray(C[ri,gi]).ravel()
    check('violin raw gene counts identical',np.array_equal(original_counts,v.raw_gene_UMIs))
    check('violin library totals identical',np.array_equal(total[ri],v.total_host_UMIs))
    check('violin CP10K arithmetic',np.allclose(original_counts/total[ri]*10000,v.CP10K,rtol=1e-12))
    check('violin log transform arithmetic',np.allclose(np.log1p(v.CP10K),v.log1p_CP10K,atol=1e-12))
    for row in vsummary.itertuples():
        sel=v[v.gene_id.eq(row.gene_id)&v.exploratory_state.eq(row.state)]
        check('violin count '+row.gene_id+row.state,len(sel)==row.n_cells)
        check('violin mean/detection '+row.gene_id+row.state,np.isclose(sel.CP10K.mean(),row.mean_CP10K) and np.isclose(sel.raw_gene_UMIs.gt(0).mean(),row.fraction_detected))
    check('violin PNG/SVG present',all((R/('granulocyte_day7_gene_violins.'+ext)).exists() for ext in ['png','svg']))
if (R/'granulocyte_gene_association_coefficients.csv').exists():
    association_cells=pd.read_csv(R/'granulocyte_gene_association_cells.csv.gz')
    coeff=pd.read_csv(R/'granulocyte_gene_association_coefficients.csv')
    assoc_summary=pd.read_csv(R/'granulocyte_gene_association_summary.csv')
    genes=['AAEL019650','AAEL008658','AAEL015163','AAEL001704']
    labels=association_cells.original_profile.astype(str).to_numpy()
    ri=a.obs_names.get_indexer(association_cells.cell_id)
    check('association exact Day7 cells',len(association_cells)==2554 and association_cells.cell_id.is_unique and np.all(ri>=0) and np.all(day[ri]==7))
    check('association fixed original profiles',np.array_equal(labels,state[ri]))
    check('association original host totals',np.array_equal(association_cells.original_host_UMIs,total[ri]))
    observed=np.column_stack([association_cells[g+'_CP10K'].to_numpy() for g in genes])
    original_counts=np.column_stack([np.asarray(C[ri,a.var_names.get_loc(g)].toarray()).ravel() for g in genes]).astype(np.int64)
    check('association raw count columns identical',np.array_equal(original_counts,association_cells[[g+'_raw_UMIs' for g in genes]].to_numpy()))
    check('association original CP10K arithmetic',np.allclose(observed,original_counts*(10000/total[ri,None]),rtol=1e-12))
    check('association coefficient observations unique',not coeff.duplicated(['immune_gene','cuticle_gene','metric','method','seed']).any())
    lookup=coeff.set_index(['immune_gene','cuticle_gene','metric','method','seed']).coefficient
    group=pd.Series(labels)
    refit_file=R/'granulocyte_gene_association_leave_out_labels.csv.gz'
    refit_group=None
    if refit_file.exists():
        refit=pd.read_csv(refit_file).set_index('cell_id')
        refit_group=pd.Series(refit.loc[association_cells.cell_id,'leave_pair_gene_out_profile'].astype(str).to_numpy())
        optional=json.loads((P/'revision_gene_association_feature_exclusion.json').read_text())
        check('association feature-exclusion ARI',np.isclose(adjusted_rand_score(refit.original_profile,refit.leave_pair_gene_out_profile),optional['all_cell_ARI_to_original']))
        d7=refit.loc[association_cells.cell_id]
        check('association Day7 feature-exclusion ARI',np.isclose(adjusted_rand_score(d7.original_profile,d7.leave_pair_gene_out_profile),optional['Day7_ARI_to_original']))
        check('association tested genes excluded from graph',optional['HVG_count_after_exclusion']==1491 and set(optional['genes_that_were_original_HVGs'])==set(genes))

    def independently_check(values,method,seed):
        # Pandas average ranks + direct profile mean-centering independently
        # check the source implementation's SciPy ranks + least-squares model.
        ranks=pd.DataFrame(values).rank(method='average')
        centered=ranks-ranks.groupby(group).transform('mean')
        depth=pd.Series(total[ri]).rank(method='average')
        depth=depth-depth.groupby(group).transform('mean')
        adjusted=centered.to_numpy()-depth.to_numpy()[:,None]*(depth.to_numpy()@centered.to_numpy())[None,:]/float(depth@depth)
        refit_centered=None if refit_group is None else ranks-ranks.groupby(refit_group).transform('mean')
        for i,g in enumerate(genes[:2]):
            for j,h in enumerate(genes[2:],2):
                expected={'Pooled Day 7':ranks[i].corr(ranks[j]),
                          'Profile-adjusted ranks':centered[i].corr(centered[j]),
                          'Profile + original-depth adjusted ranks':np.corrcoef(adjusted[:,i],adjusted[:,j])[0,1]}
                for name in ['G1','G2']:
                    mask=group.eq(name)
                    expected['Within '+name]=pd.Series(values[mask,i]).rank(method='average').corr(pd.Series(values[mask,j]).rank(method='average'))
                if refit_centered is not None:expected['Leave-pair-gene-out profile-adjusted ranks']=refit_centered[i].corr(refit_centered[j])
                for metric,value in expected.items():
                    check(f'independent association {g}/{h} {metric} {method} {seed}',np.isclose(value,lookup.loc[(g,h,metric,method,seed)],atol=1e-10))
    # Recompute from exact integer inputs before ranking. CSV round-trip
    # rounding can split mathematical ties by one floating-point unit.
    independently_check(original_counts*(10000/total[ri,None]),'Original',0)
    categories=np.column_stack([original_counts,total[ri]-original_counts.sum(axis=1)])
    for seed in [17,29,43,71,101]:
        rng=np.random.default_rng(seed)
        matched=np.vstack([rng.multivariate_hypergeometric(row,1000) for row in categories])
        check('association technical draw total '+str(seed),np.all(matched.sum(axis=1)==1000))
        independently_check(matched[:,:4]*10.,'Exact1000',seed)
    for row in assoc_summary.itertuples():
        observed_draws=coeff[coeff.immune_gene.eq(row.immune_gene)&coeff.cuticle_gene.eq(row.cuticle_gene)&coeff.metric.eq(row.metric)&coeff.method.eq('Exact1000')].coefficient
        check('association technical summary '+row.immune_gene+'/'+row.cuticle_gene+row.metric,
              len(observed_draws)==5 and np.isclose(np.median(observed_draws),row.exact1000_median))
    check('association no inference columns',not any('pval' in c.lower() or c.lower()=='fdr' for c in coeff.columns))
    check('association source Gra-Cut acknowledged','already' in json.loads((P/'revision_gene_association_protocol.json').read_text())['source_novelty'])
    wide=pd.read_csv(R/'granulocyte_gene_association_wide.csv')
    check('association chart has four unique pairs',len(wide)==4 and not wide.duplicated(['immune_gene','cuticle_gene']).any())
    metrics={'pooled_rho':'Pooled Day 7','within_G1_rho':'Within G1','within_G2_rho':'Within G2',
             'profile_adjusted_rank_correlation':'Profile-adjusted ranks',
             'profile_depth_adjusted_rank_correlation':'Profile + original-depth adjusted ranks',
             'leave_four_genes_out_adjusted_r':'Leave-pair-gene-out profile-adjusted ranks'}
    for row in wide.itertuples():
        for column,metric in metrics.items():
            check('association chart coefficient '+row.immune_gene+'/'+row.cuticle_gene+' '+column,
                  np.isclose(getattr(row,column),lookup.loc[(row.immune_gene,row.cuticle_gene,metric,'Original',0)],atol=1e-12))
    check('association chart feature-exclusion aliases match',np.allclose(wide.leave_four_genes_out_adjusted_r,wide.leave_pair_gene_out_adjusted_rank_correlation))
    check('association scatter figure PNG/SVG present',all((R/('granulocyte_gene_association_scatter_summary.'+ext)).exists() for ext in ['png','svg']))
record={'status':'PASS','checks':len(checks),'results':checks,
        'meaning':'Internal source/count/effect/cluster arithmetic and explicit non-estimability checks. No biological state or time-effect validation.'}
(P/'REVISION_VALIDATION.json').write_text(json.dumps(record,indent=2))
print('Revision validation PASS:',len(checks),'checks')
