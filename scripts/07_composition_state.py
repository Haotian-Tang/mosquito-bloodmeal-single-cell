"""New exploratory analysis: captured composition versus within-reference-type change.

An exact symmetric accounting identity on LINEAR mean CP10K expression, not a
causal mediation analysis. Biological time-effect inference remains disabled.
Analysis choices below were fixed after the baseline reanalysis, before computing
these extension results. No first-in-literature novelty is claimed.
"""
from common import *
from scipy import sparse
from scipy.stats import spearmanr

P=dict(version=1,question='Does a pooled expression contrast arise from captured-cell composition or within-reference-type expression?',
    scope='Within each tissue, fixed reference types with >=100 cells at both endpoints; renormalize proportions within this common compartment',
    units='Mean per-cell CP10K on the linear scale',min_cells_original=100,min_cells_depth_subset=30,
    composition='sum_k (p7-p2)*(mu7+mu2)/2',within_type='sum_k (p7+p2)*(mu7-mu2)/2',
    reference='symmetric midpoint proportions; also check day2 and day7 reference weights',
    expression_filter='mean observed CP10K >=0.5 and >=10% detection in either endpoint',
    reversal='observed and fixed-composition log2 ratios have opposite signs; both abs >=0.5; +1 pseudocount',
    hidden='abs(observed log2 ratio)<0.25, abs(fixed-composition log2 ratio)>=0.5, opposing nonzero components',
    composition_dominated='abs(observed log2 ratio)>=0.5 and abs(C)/(abs(C)+abs(W))>=0.75',
    within_type_dominated='abs(observed log2 ratio)>=0.5 and abs(W)/(abs(C)+abs(W))>=0.75',
    depth_targets=[500,1000],rarefaction='Exact per-cell multivariate hypergeometric subsampling; restrict original cells to total>=target',
    seeds=[17,29,43,71,101],robust_reversal='original reversal + same reversal in >=4/5 rarefactions at EACH target + both endpoint reference within-type contrasts oppose original observed direction',
    prior_illustrative_genes=['AAEL012340','AAEL002360','AAEL004522'],
    resampling_unit='Technical molecules within observed cells; not biological replicates',
    pvalues=False,causal_attribution=False,external_validation=False)
protocol_path=TABLES/'extension_protocol.json'
if protocol_path.exists():assert json.loads(protocol_path.read_text())==P,'Version the extension protocol before changing its decisions.'
else:protocol_path.write_text(json.dumps(P,indent=2))
ann=pd.read_csv(ROOT/'data/gene_annotation.csv').fillna('').set_index('gene_id')
coverage=[];depthdraws=[];identities=[];statecontrib=[];summaries=[];all_results=[];prior=[]

def decompose(X,types,days,names,gene_ids,prefix):
    # X is already linear per-cell CP10K; all included reference types exist at both times.
    mu=[];props=[];observed=[]
    for day in [2,7]:
        counts=np.array([np.sum((days==day)&(types==ct)) for ct in names],dtype=int)
        assert (counts>0).all()
        props.append(counts/counts.sum())
        mu.append(np.vstack([np.asarray(X[(days==day)&(types==ct)].mean(axis=0)).ravel() for ct in names]))
        observed.append(props[-1]@mu[-1])
    p2,p7=props;m2,m7=mu
    C=((p7-p2)[:,None]*(m7+m2)/2).sum(axis=0)
    W=((p7+p2)[:,None]*(m7-m2)/2).sum(axis=0)
    delta=observed[1]-observed[0]
    err=float(np.max(np.abs(C+W-delta)))
    assert err<1e-7,(prefix,err)
    fixed=(p2+p7)/2;std2=fixed@m2;std7=fixed@m7
    r=pd.DataFrame(dict(gene_id=gene_ids,observed_mean_day2=observed[0],observed_mean_day7=observed[1],
        observed_delta=delta,composition_component=C,within_type_component=W,
        standardized_mean_day2=std2,standardized_mean_day7=std7,
        observed_log2_ratio=np.log2((observed[1]+1)/(observed[0]+1)),
        standardized_log2_ratio=np.log2((std7+1)/(std2+1)),
        day2_reference_within_change=p2@(m7-m2),day7_reference_within_change=p7@(m7-m2),
        composition_absolute_share=np.abs(C)/np.maximum(np.abs(C)+np.abs(W),1e-20)))
    identities.append(dict(run=prefix,max_identity_error=err))
    return r,props,mu

def classify(d,eligible):
    obs=d.observed_log2_ratio.to_numpy();std=d.standardized_log2_ratio.to_numpy()
    opp=(d.composition_component*d.within_type_component<0).to_numpy()
    rev=eligible&(obs*std<0)&(np.abs(obs)>=.5)&(np.abs(std)>=.5)
    hidden=eligible&(np.abs(obs)<.25)&(np.abs(std)>=.5)&opp
    comp=eligible&(np.abs(obs)>=.5)&(d.composition_absolute_share.to_numpy()>=.75)
    within=eligible&(np.abs(obs)>=.5)&(d.composition_absolute_share.to_numpy()<=.25)
    return np.select([rev,hidden,comp,within],['Direction reversal','Masked within-type change','Composition dominated','Within-type dominated'],default='Mixed / small contrast')

for tissue in ['midgut','fatbody']:
    a=load(tissue);C=a.layers['counts'].tocsr()
    ct=a.obs.author_cell_type.astype(str).to_numpy();day=a.obs.day.to_numpy()
    tab=pd.crosstab(a.obs.author_cell_type,a.obs.day)
    names=sorted(tab.index[(tab[2]>=100)&(tab[7]>=100)].astype(str))
    keep=np.isin(ct,names);X=C[keep].copy();types=ct[keep];days=day[keep]
    total=np.asarray(X.sum(axis=1)).ravel()
    normalized=X.multiply((10000/total)[:,None]).tocsr()
    base,props,mu=decompose(normalized,types,days,names,a.var_names,tissue+'_original')
    pct=[]
    for d in [2,7]:pct.append(np.asarray((X[days==d]>0).mean(axis=0)).ravel())
    eligible=((base.observed_mean_day2+base.observed_mean_day7)/2>=.5)&(np.maximum(*pct)>=.1)
    base['eligible_gene']=eligible.to_numpy();base['category']=classify(base,eligible.to_numpy())
    base['tissue']=tissue
    base=base.join(ann,on='gene_id').fillna('')
    for d in [2,7]:
        coverage.append(dict(tissue=tissue,scope='original common compartment',target=0,day=d,
            included_cells=int(np.sum(days==d)),all_author_cells=int(np.sum(day==d)),
            retained_fraction=float(np.sum(days==d)/np.sum(day==d)),reference_types=';'.join(names)))
    for i,name in enumerate(names):
        for j,d in enumerate([2,7]):
            coverage.append(dict(tissue=tissue,scope='type composition',target=0,day=d,cell_type=name,
                included_cells=int(np.sum((types==name)&(days==d))),proportion=props[j][i]))
        # Contributions by type are retained for every eligible gene.
        for g in np.flatnonzero(eligible):
            statecontrib.append(dict(tissue=tissue,cell_type=name,gene_id=a.var_names[g],
                proportion_day2=props[0][i],proportion_day7=props[1][i],mean_day2=mu[0][i,g],mean_day7=mu[1][i,g],
                composition_contribution=(props[1][i]-props[0][i])*(mu[1][i,g]+mu[0][i,g])/2,
                within_type_contribution=(props[1][i]+props[0][i])*(mu[1][i,g]-mu[0][i,g])/2))
    # Repeat exact molecule matching; never use cells as independent time replicates.
    for target in P['depth_targets']:
        good=total>=target
        counts2={name:int(np.sum(good&(types==name)&(days==2))) for name in names}
        counts7={name:int(np.sum(good&(types==name)&(days==7))) for name in names}
        assert min(list(counts2.values())+list(counts7.values()))>=30,(tissue,target,counts2,counts7)
        c=X[good].copy();ty=types[good];dy=days[good]
        n=np.asarray(c.sum(axis=1)).ravel()
        rest=c.multiply((10000/n)[:,None]).tocsr()
        restricted,_,_=decompose(rest,ty,dy,names,a.var_names,f'{tissue}_restricted_{target}')
        restricted['tissue']=tissue;restricted['target']=target
        restricted.to_csv(TABLES/f'{tissue}_composition_restricted_{target}.csv.gz',index=False)
        for d in [2,7]:
            coverage.append(dict(tissue=tissue,scope='depth-qualified common compartment',target=target,day=d,
                included_cells=int(np.sum(dy==d)),all_author_cells=int(np.sum(day==d)),
                retained_fraction=float(np.sum(dy==d)/np.sum(day==d)),reference_types=';'.join(names)))
        for seed in P['seeds']:
            rng=np.random.default_rng(seed);thin=c.copy()
            for i in range(c.shape[0]):
                lo,hi=c.indptr[i:i+2]
                thin.data[lo:hi]=rng.multivariate_hypergeometric(c.data[lo:hi].astype(np.int64),target)
            thin.eliminate_zeros()
            assert np.all(np.asarray(thin.sum(axis=1)).ravel()==target)
            expr=thin.astype(float)*(10000/target)
            res,_,_=decompose(expr,ty,dy,names,a.var_names,f'{tissue}_exact_{target}_seed{seed}')
            fraction=[]
            for d in [2,7]:fraction.append(np.asarray((thin[dy==d]>0).mean(axis=0)).ravel())
            ok=((res.observed_mean_day2+res.observed_mean_day7)/2>=.5)&(np.maximum(*fraction)>=.1)
            cat=classify(res,ok.to_numpy())
            depthdraws.append(pd.DataFrame(dict(tissue=tissue,target=target,seed=seed,gene_id=a.var_names,
                observed_delta=res.observed_delta,composition_component=res.composition_component,
                within_type_component=res.within_type_component,observed_log2_ratio=res.observed_log2_ratio,
                standardized_log2_ratio=res.standardized_log2_ratio,eligible_gene=ok,category=cat)))
            print(tissue,'exact molecule matching:',target,'seed',seed,flush=True)
    draws=pd.concat([d for d in depthdraws if d.tissue.iloc[0]==tissue],ignore_index=True)
    for target in P['depth_targets']:
        dg=draws[draws.target==target]
        grouped=dg.groupby('gene_id')
        reversal=dg.assign(rev=dg.category.eq('Direction reversal')).groupby('gene_id').rev.mean()
        base[f'reversal_fraction_at_{target}']=base.gene_id.map(reversal)
        for column in ['composition_component','within_type_component','observed_log2_ratio','standardized_log2_ratio']:
            base[f'median_{column}_at_{target}']=base.gene_id.map(grouped[column].median())
        within_sign=dg.assign(agree=np.sign(dg.within_type_component.to_numpy())==np.sign(base.set_index('gene_id').loc[dg.gene_id,'within_type_component'].to_numpy()))
        base[f'within_direction_agreement_at_{target}']=base.gene_id.map(within_sign.groupby('gene_id').agree.mean())
    base['reference_weight_direction_stable']=np.sign(base.day2_reference_within_change)==np.sign(base.day7_reference_within_change)
    base['robust_direction_reversal']=(base.category.eq('Direction reversal')&
        (base.reversal_fraction_at_500>=.8)&(base.reversal_fraction_at_1000>=.8)&
        (base.day2_reference_within_change*base.observed_delta<0)&(base.day7_reference_within_change*base.observed_delta<0))
    base.to_csv(TABLES/(tissue+'_composition_state_decomposition.csv.gz'),index=False)
    base[base.eligible_gene].to_csv(TABLES/(tissue+'_composition_state_candidates.csv'),index=False)
    base[base.robust_direction_reversal].to_csv(TABLES/(tissue+'_robust_reversal_genes.csv'),index=False)
    base[base.gene_id.isin(P['prior_illustrative_genes'])].to_csv(TABLES/(tissue+'_prior_gene_decomposition.csv'),index=False)
    all_results.append(base)
    summaries.append(dict(tissue=tissue,reference_types=len(names),cells_day2=int(sum(days==2)),cells_day7=int(sum(days==7)),
        eligible_genes=int(base.eligible_gene.sum()),raw_reversals=int(base.category.eq('Direction reversal').sum()),
        raw_masked=int(base.category.eq('Masked within-type change').sum()),robust_reversals=int(base.robust_direction_reversal.sum()),
        composition_dominated=int(base.category.eq('Composition dominated').sum()),
        within_type_dominated=int(base.category.eq('Within-type dominated').sum())))
pd.DataFrame(coverage).to_csv(TABLES/'extension_scope_coverage.csv',index=False)
pd.DataFrame(statecontrib).to_csv(TABLES/'extension_cell_type_contributions.csv.gz',index=False)
pd.concat(depthdraws,ignore_index=True).to_csv(TABLES/'extension_exact_depth_draws.csv.gz',index=False)
pd.DataFrame(identities).to_csv(TABLES/'extension_identity_checks.csv',index=False)
pd.DataFrame(summaries).to_csv(TABLES/'extension_summary.csv',index=False)
print(pd.DataFrame(summaries).to_string(index=False),flush=True)

# Visual summaries of original and depth-matched components, without p-values.
for tissue in ['midgut','fatbody']:
    b=next(x for x in all_results if x.tissue.iloc[0]==tissue)
    valid=b[b.eligible_gene].copy()
    fig,ax=plt.subplots(figsize=(7.5,6))
    palette={'Direction reversal':'#A54B81','Masked within-type change':'#99702F','Composition dominated':'#D7833D',
             'Within-type dominated':'#187F89','Mixed / small contrast':'#B5C4C2'}
    for category in palette:
        d=valid[valid.category==category]
        ax.scatter(d.composition_component,d.within_type_component,s=10,c=palette[category],label=f'{category} ({len(d)})',alpha=.6,rasterized=True,linewidths=0)
    ax.set_xscale('symlog',linthresh=.1);ax.set_yscale('symlog',linthresh=.1)
    ax.axhline(0,c='#7B8C89',lw=.7);ax.axvline(0,c='#7B8C89',lw=.7)
    lim=max(np.abs(valid.composition_component).max(),np.abs(valid.within_type_component).max())
    ax.plot([-lim,lim],[lim,-lim],ls='--',c='#7B8C89',lw=.8,label='Perfect cancellation')
    ax.set(xlabel='Captured-composition component (CP10K)',ylabel='Within-reference-type component (CP10K)',
        title=tissue.title()+' · why does aggregate expression change?')
    ax.legend(fontsize=8,loc='upper left',frameon=False);savefig(tissue+'_extension_component_map')
    # Stable raw reversals are prioritized, but never fabricate examples if none pass.
    top=valid[valid.robust_direction_reversal].copy()
    if len(top)<6:
        top=pd.concat([top,valid[valid.category.eq('Direction reversal')]]).drop_duplicates('gene_id')
    top['strength']=np.minimum(top.observed_log2_ratio.abs(),top.standardized_log2_ratio.abs())
    top=top.nlargest(8,'strength')
    if len(top):
        top.to_csv(TABLES/(tissue+'_displayed_reversal_examples.csv'),index=False)
        fig,axes=plt.subplots(2,4,figsize=(14,6.5))
        for ax,(_,r) in zip(axes.flat,top.iterrows()):
            ax.plot([2,7],[r.observed_mean_day2,r.observed_mean_day7],marker='o',color='#D7833D',label='Observed mixture')
            ax.plot([2,7],[r.standardized_mean_day2,r.standardized_mean_day7],marker='o',color='#187F89',label='Fixed composition')
            ax.set(xticks=[2,7],xlabel='Day',ylabel='Mean CP10K')
            ax.set_title((r.abbreviation or r.symbol or r.gene_id)+'\n'+('Depth-stable reversal' if r.robust_direction_reversal else 'Exploratory; fails strict depth gate'),fontsize=8)
        for ax in axes.flat[len(top):]:ax.axis('off')
        handles,labels=axes.flat[0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.5,1.02))
        fig.suptitle(tissue.title()+' · aggregate vs composition-standardized profiles',y=1.07)
        fig.tight_layout();savefig(tissue+'_extension_reversal_profiles')
    # Fixed genes are shown regardless of whether they support a preferred story.
    q=b[b.gene_id.isin(P['prior_illustrative_genes'])].copy()
    q['label']=q.gene_id.map({'AAEL012340':'Lipase 1','AAEL002360':'CHYM','AAEL004522':'GAM1'})
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for ax,target in zip(axes,[0,500]):
        cols=['composition_component','within_type_component'] if target==0 else ['median_composition_component_at_500','median_within_type_component_at_500']
        show=q.set_index('label')[cols];show.columns=['Captured composition','Within reference type']
        show.plot.barh(ax=ax,color=['#D7833D','#187F89']);ax.axvline(0,c='#7B8C89',lw=.7)
        ax.set(title='Original normalized counts' if target==0 else 'Median of five exact 500-UMI draws',
            xlabel='Signed contribution to observed mean change (CP10K)',ylabel='')
        ax.legend(frameon=False,fontsize=8)
    fig.suptitle(tissue.title()+' · decomposition of previously illustrated genes')
    fig.tight_layout();savefig(tissue+'_extension_prior_gene_components')
