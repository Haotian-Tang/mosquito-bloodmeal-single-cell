"""Descriptive day-7/day-2 changes within cell types. NO cell-level DEG p-values.

One pooled library per timepoint makes biological-replicate dispersion
unidentifiable. We therefore report observed effects, not inferential DEGs.
"""
from common import *
from scipy import sparse
from scipy.stats import spearmanr

ann=pd.read_csv(ROOT/'data/gene_annotation.csv').set_index('gene_id').fillna('')
all_tables=[];eligibility=[];sensitivity=[];top_tables=[]
for tissue in ['midgut','fatbody']:
    a=load(tissue);X=a.layers['counts'].tocsr();norm=a.X.copy();norm.data=np.expm1(norm.data)
    # Prespecified count-matched thinning sensitivity: retain cells with >=500
    # host UMIs, binomially thin each to an expected 500; not exact rarefaction.
    rng=np.random.default_rng(SEED)
    Xthin=X.copy()
    probs=np.minimum(500/np.maximum(a.obs.n_counts.to_numpy(),1),1)
    Xthin.data=rng.binomial(Xthin.data,np.repeat(probs,np.diff(Xthin.indptr))).astype(np.int32)
    Xthin.eliminate_zeros()
    for ct in sorted(a.obs.author_cell_type.unique()):
        idx2=np.flatnonzero(a.obs.author_cell_type.eq(ct)&a.obs.day.eq(2))
        idx7=np.flatnonzero(a.obs.author_cell_type.eq(ct)&a.obs.day.eq(7))
        n2,n7=len(idx2),len(idx7)
        eligibility.append(dict(tissue=tissue,cell_type=ct,day2_cells=n2,day7_cells=n7,eligible=min(n2,n7)>=30))
        if min(n2,n7)<30:continue
        s2=np.asarray(X[idx2].sum(axis=0)).ravel();s7=np.asarray(X[idx7].sum(axis=0)).ravel()
        c2,c7,lfc=effect(s2,s7)
        mn2=np.asarray(norm[idx2].mean(axis=0)).ravel();mn7=np.asarray(norm[idx7].mean(axis=0)).ravel()
        mlfc=np.log2((mn7+1)/(mn2+1))
        pct2=np.asarray((X[idx2]>0).mean(axis=0)).ravel();pct7=np.asarray((X[idx7]>0).mean(axis=0)).ravel()
        eligible=(np.maximum(pct2,pct7)>=.1)&((s2+s7)>=20)&((c2+c7)/2>=10)
        ctname=str(ct)
        d=pd.DataFrame(dict(gene_id=a.var_names,tissue=tissue,cell_type=ctname,n_day2=n2,n_day7=n7,
            counts_day2=s2,counts_day7=s7,CPM_day2=c2,CPM_day7=c7,log2_CPM_ratio_7_vs_2=lfc,
            mean_CP10K_day2=mn2,mean_CP10K_day7=mn7,log2_mean_normalized_ratio=mlfc,
            pct_detected_day2=pct2,pct_detected_day7=pct7,detection_difference=pct7-pct2,
            eligible_gene=eligible))
        d=d.join(ann,on='gene_id').fillna('')
        d['effect_direction']=np.where(lfc>=0,'Higher at day 7','Higher at day 2')
        d['candidate_effect']=eligible&(np.abs(lfc)>=1)
        d['normalization_direction_agreement']=np.sign(lfc)==np.sign(mlfc)
        # Depth sensitivity restricts both groups to >=500 original UMIs.
        j2=idx2[a.obs.n_counts.to_numpy()[idx2]>=500];j7=idx7[a.obs.n_counts.to_numpy()[idx7]>=500]
        d['thinning_eligible_cells']=min(len(j2),len(j7))>=30
        if min(len(j2),len(j7))>=30:
            _,_,thin_lfc=effect(np.asarray(Xthin[j2].sum(axis=0)),np.asarray(Xthin[j7].sum(axis=0)))
            d['thinned_log2_CPM_ratio']=thin_lfc
            d['thinning_direction_agreement']=np.sign(lfc)==np.sign(thin_lfc)
        else:
            d['thinned_log2_CPM_ratio']=np.nan;d['thinning_direction_agreement']=False
        # Equal cell counts (max 500 per group), 20 seeded subsamples.
        k=min(n2,n7,500);sub=[]
        for rep in range(20):
            b2=rng.choice(idx2,k,replace=False);b7=rng.choice(idx7,k,replace=False)
            _,_,r=effect(np.asarray(X[b2].sum(axis=0)),np.asarray(X[b7].sum(axis=0)))
            sub.append(r)
        sub=np.asarray(sub)
        d['balanced_cell_sign_agreement']=(np.sign(sub)==np.sign(lfc)).mean(axis=0)
        d['balanced_log2_ratio_median']=np.median(sub,axis=0)
        # This flag is a technical stability heuristic, NOT validation or FDR.
        d['technically_consistent_candidate']=(d.candidate_effect&d.normalization_direction_agreement&
            d.thinning_direction_agreement&(d.balanced_cell_sign_agreement>=.9))
        all_tables.append(d)
        candidate=d[d.candidate_effect]
        sensitivity.append(dict(tissue=tissue,cell_type=ctname,n_day2=n2,n_day7=n7,eligible_genes=int(eligible.sum()),
            candidates=len(candidate),technically_consistent_candidates=int(d.technically_consistent_candidate.sum()),
            normalization_spearman=float(spearmanr(lfc[eligible],mlfc[eligible]).statistic),
            thinning_cells_day2=len(j2),thinning_cells_day7=len(j7),
            mean_median_UMI_ratio=float(a.obs.n_counts.iloc[idx7].median()/a.obs.n_counts.iloc[idx2].median())))
        for direction in ['Higher at day 2','Higher at day 7']:
            v=d[d.technically_consistent_candidate&d.effect_direction.eq(direction)].copy()
            v['abs_effect']=v.log2_CPM_ratio_7_vs_2.abs()
            top_tables.append(v.sort_values('abs_effect',ascending=False).head(10))
    tissue_df=pd.concat([d for d in all_tables if d.tissue.iloc[0]==tissue],ignore_index=True)
    tissue_df.to_csv(TABLES/(tissue+'_all_temporal_effects.csv.gz'),index=False)
    tissue_df[tissue_df.candidate_effect].to_csv(TABLES/(tissue+'_temporal_candidates.csv'),index=False)
    # MA display deliberately uses effect sizes, no volcano/inferential p-values.
    allgenes=[]
    for day in [2,7]:allgenes.append(np.asarray(X[a.obs.day.eq(day).to_numpy()].sum(axis=0)).ravel())
    c2,c7,r=effect(*allgenes)
    fig,ax=plt.subplots(figsize=(8,5))
    xx=np.log2((c2+c7)/2+1)
    colors=np.where(r>=1,'#187F89',np.where(r<=-1,'#DC813A','#BEC9CB'))
    ax.scatter(xx,r,s=5,c=colors,alpha=.6,rasterized=True,linewidths=0)
    for y in [-1,0,1]:ax.axhline(y,color='#7D898B',lw=.6,ls='--')
    ax.set(xlabel='log2(mean CPM + 1)',ylabel='Observed log2 CPM ratio (day 7 / day 2)',
        title=tissue.title()+' · pooled expression change (composition-dependent)')
    savefig(tissue+'_pooled_MA')
pd.DataFrame(eligibility).to_csv(TABLES/'contrast_eligibility.csv',index=False)
pd.DataFrame(sensitivity).to_csv(TABLES/'temporal_sensitivity_summary.csv',index=False)
pd.concat(top_tables,ignore_index=True).to_csv(TABLES/'top_temporal_candidates.csv',index=False)
dump('temporal_protocol.json',dict(contrast='day7 / day2',min_cells_per_type_timepoint=30,
    gene_filter='max detection >=10%, sum raw counts >=20, mean CPM >=10',
    candidate='abs(log2((CPM7+1)/(CPM2+1))) >=1; descriptive threshold only',
    normalization_sensitivity='ratio of per-cell mean CP10K with +1 pseudocount',
    balanced_cell_sensitivity='20 subsamples; equal n=min(n2,n7,500), without replacement, seed 42',
    thinning_sensitivity='cells >=500 host UMIs, binomial thinning to expected 500 UMIs per cell, seed 42',
    stability_flag='candidate + same direction under two normalization choices and thinning + >=90% balanced-cell sign agreement',
    biological_replication=False,p_values_computed=False,FDR_computed=False,
    bootstrap_confidence_intervals=False,continuous_trajectory_fitted=False))
print('Temporal effects complete',pd.DataFrame(sensitivity).to_string(index=False),flush=True)
