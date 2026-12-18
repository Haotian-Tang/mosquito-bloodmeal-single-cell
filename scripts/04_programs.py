"""Published mosquito gene-set scores and descriptive regulatory candidates.

Scores are cohort-relative expression summaries, not direct pathway activity.
No donor/timepoint p-values or causality claims are made.
"""
from common import *
from scipy import sparse
sets=json.loads((ROOT/'data/gene_sets.json').read_text())
annotations=pd.read_csv(ROOT/'data/gene_annotation.csv').fillna('')
TF=set(annotations.loc[annotations.GO_function_ids.str.contains('GO:0003700',regex=False),'gene_id'])
coverage=[];summary=[];overlaps=[];regulators=[];gene_panels=[];program_sensitivity=[]
FOCUS=['Digestion | '+x for x in ['Peptidases','Lipid Digestion','Lipid Transporters','Sugar Transporters','Amino Acid Transporters','AmylasesMaltases & Glucosidases']]+[
    'Metabolism | Glycolysis/Gluconeogenesis','Metabolism | TCA_cycle','Metabolism | Oxidative_phosphorylation',
    'Metabolism | Glutathione_metabolism','Metabolism | Fatty_acid_biosynthesis','Metabolism | Fatty_acid_degradation',
    'Immunity | Effector Molecules','Immunity | Recognition','Immunity | Stress','Immunity | RNAinterference',
    'Immune family | IMDSIG','Immune family | TOLLSIG']
dump('program_display_protocol.json',dict(focus=FOCUS,min_variable_members=3,min_cells=30,
    score='Mean gene z-score of log1p CP10K expression, standardized across all retained cells within each tissue',
    comparisons='Observed day7 - day2 mean program score within author reference cell type',
    pvalues=False,cross_tissue_absolute_scores_comparable=False))
for tissue in ['midgut','fatbody']:
    a=load(tissue);X=a.X.tocsr();ct=a.obs.author_cell_type.astype(str);day=a.obs.day.to_numpy()
    m=np.asarray(X.mean(axis=0)).ravel();v=np.asarray(X.power(2).mean(axis=0)).ravel()-m*m
    sd=np.sqrt(np.maximum(v,0));names=[];cols=[]
    # Same gene standardization as the main scores, with one count-thinned draw.
    rng=np.random.default_rng(SEED)
    thin=a.layers['counts'].copy().tocsr()
    probs=np.minimum(500/np.maximum(a.obs.n_counts.to_numpy(),1),1)
    thin.data=rng.binomial(thin.data,np.repeat(probs,np.diff(thin.indptr))).astype(np.float32)
    thin.eliminate_zeros()
    totals=np.asarray(thin.sum(axis=1)).ravel()
    thin=thin.multiply((10000/np.maximum(totals,1))[:,None]).tocsr()
    thin.data=np.log1p(thin.data)
    thincols=[]
    for name,members in sets.items():
        idx=a.var_names.get_indexer(members);idx=idx[idx>=0];idx=idx[sd[idx]>.01]
        coverage.append(dict(tissue=tissue,program=name,source_genes=len(members),variable_genes=len(idx),coverage=len(idx)/len(members),score_computed=len(idx)>=3))
        if len(idx)<3:continue
        score=np.asarray(X[:,idx]@(1/sd[idx])).ravel()/len(idx)-(m[idx]/sd[idx]).mean()
        cols.append(score.astype(np.float32));names.append(name)
        scorethin=np.asarray(thin[:,idx]@(1/sd[idx])).ravel()/len(idx)-(m[idx]/sd[idx]).mean()
        thincols.append(scorethin.astype(np.float32))
    scores=pd.DataFrame(np.column_stack(cols),index=a.obs_names,columns=names)
    thinscores=pd.DataFrame(np.column_stack(thincols),index=a.obs_names,columns=names)
    scores.to_csv(PROCESSED/(tissue+'_cell_program_scores.csv.gz'))
    for c in sorted(ct.unique()):
        mask=ct.eq(c).to_numpy();i2=np.flatnonzero(mask&(day==2));i7=np.flatnonzero(mask&(day==7))
        if min(len(i2),len(i7))<30:continue
        for name in names:
            u=scores[name].to_numpy();x=u[i2];y=u[i7]
            summary.append(dict(tissue=tissue,cell_type=c,program=name,n_day2=len(x),n_day7=len(y),
                 mean_day2=float(x.mean()),mean_day7=float(y.mean()),delta_7_minus_2=float(y.mean()-x.mean()),
                 median_day2=float(np.median(x)),median_day7=float(np.median(y))))
            j2=i2[a.obs.n_counts.to_numpy()[i2]>=500];j7=i7[a.obs.n_counts.to_numpy()[i7]>=500]
            if min(len(j2),len(j7))>=30:
                vthin=thinscores[name].to_numpy()
                original_restricted=float(u[j7].mean()-u[j2].mean())
                thindelta=float(vthin[j7].mean()-vthin[j2].mean())
            else:original_restricted=thindelta=np.nan
            program_sensitivity.append(dict(tissue=tissue,cell_type=c,program=name,
                original_delta=float(y.mean()-x.mean()),restricted_original_delta=original_restricted,
                thinned_delta=thindelta,thinning_cells_day2=len(j2),thinning_cells_day7=len(j7),
                direction_agreement=bool(np.isfinite(thindelta) and np.sign(thindelta)==np.sign(y.mean()-x.mean()))))
    df=pd.DataFrame([r for r in summary if r['tissue']==tissue])
    pivot=df.pivot(index='cell_type',columns='program',values='delta_7_minus_2')
    focus=[x for x in FOCUS if x in pivot.columns]
    fig,ax=plt.subplots(figsize=(12,6.5))
    show=pivot[focus].T.rename(columns=short,index=lambda s:s.split(' | ')[1].replace('_',' '))
    vmax=max(.1,np.quantile(np.abs(show.to_numpy()),.95))
    sns.heatmap(show,ax=ax,cmap='vlag',center=0,vmin=-vmax,vmax=vmax,cbar_kws={'label':'Observed score difference: day 7 − day 2'})
    ax.set(xlabel='',ylabel='',title=tissue.title()+' · digestion, metabolism and immune programs')
    savefig(tissue+'_temporal_program_heatmap')
    for collection in ['Metabolism','Immunity','Digestion','Immune family']:
        use=[x for x in pivot.columns if x.startswith(collection+' | ')]
        fig,ax=plt.subplots(figsize=(12,max(4,len(use)*.22)))
        sns.heatmap(pivot[use].T.rename(columns=short,index=lambda s:s.split(' | ')[1].replace('_',' ')),ax=ax,
            cmap='vlag',center=0,vmin=-vmax,vmax=vmax,cbar_kws={'label':'Observed day 7 − day 2 score difference'})
        ax.set(title=tissue.title()+' · all '+collection+' programs',xlabel='',ylabel='')
        savefig(tissue+'_all_programs_'+collection.replace(' ','_'))
    # Two observed endpoints; line segments merely join summaries, not fitted dynamics.
    best=df[df.program.isin(focus)].copy();best['absdelta']=best.delta_7_minus_2.abs()
    best=best.sort_values('absdelta',ascending=False).head(8)
    fig,axes=plt.subplots(2,4,figsize=(14,6.5))
    for ax,(_,r) in zip(axes.flat,best.iterrows()):
        ax.plot([2,7],[r.mean_day2,r.mean_day7],color='#607276',lw=1.5)
        ax.scatter([2,7],[r.mean_day2,r.mean_day7],c=[DAY_COLORS['2dpbm'],DAY_COLORS['7dpbm']],s=45,zorder=3)
        ax.set(xticks=[2,7],xlabel='Day after bloodmeal',ylabel='Mean relative score')
        ax.set_title(short(r.cell_type)+'\n'+r.program.split(' | ')[1].replace('_',' '),fontsize=8)
    fig.suptitle(tissue.title()+' · largest displayed program contrasts (descriptive selection)')
    fig.tight_layout();savefig(tissue+'_two_timepoint_program_profiles')
    effects=pd.read_csv(TABLES/(tissue+'_all_temporal_effects.csv.gz')).fillna('')
    # Gene-set membership fractions: no enrichment hypothesis tests.
    for c,g in effects.groupby('cell_type',sort=True):
        universe=set(g.loc[g.eligible_gene,'gene_id'])
        for name,members in sets.items():
            members=set(members)&universe
            if len(members)<3:continue
            d=g[g.gene_id.isin(members)]
            up=d[d.candidate_effect&(d.log2_CPM_ratio_7_vs_2>0)]
            down=d[d.candidate_effect&(d.log2_CPM_ratio_7_vs_2<0)]
            overlaps.append(dict(tissue=tissue,cell_type=c,program=name,eligible_member_genes=len(members),
                higher_day7=len(up),higher_day2=len(down),fraction_higher_day7=len(up)/len(members),
                fraction_higher_day2=len(down)/len(members),median_log2_CPM_ratio=float(d.log2_CPM_ratio_7_vs_2.median())))
    regs=effects[effects.gene_id.isin(TF)&effects.eligible_gene].copy();regulators.append(regs)
    # Pick the best represented type with >=100 cells at each endpoint for gene profiles.
    eligible=pd.read_csv(TABLES/'contrast_eligibility.csv')
    el=eligible[(eligible.tissue==tissue)&(eligible.day2_cells>=100)&(eligible.day7_cells>=100)].copy()
    el['min_cells']=el[['day2_cells','day7_cells']].min(axis=1)
    focusct=el.sort_values('min_cells',ascending=False).iloc[0].cell_type
    candidates=effects[(effects.cell_type==focusct)&effects.technically_consistent_candidate].copy()
    candidates['absolute']=candidates.log2_CPM_ratio_7_vs_2.abs()
    chosen=pd.concat([candidates[candidates.log2_CPM_ratio_7_vs_2<0].nlargest(6,'absolute'),
                     candidates[candidates.log2_CPM_ratio_7_vs_2>0].nlargest(6,'absolute')])
    gene_panels.append(chosen)
    fig,axes=plt.subplots(3,4,figsize=(13,8))
    for ax,(_,r) in zip(axes.flat,chosen.iterrows()):
        ax.plot([2,7],np.log2([r.mean_CP10K_day2+1,r.mean_CP10K_day7+1]),color='#6A7D80',lw=1.5)
        ax.scatter([2,7],np.log2([r.mean_CP10K_day2+1,r.mean_CP10K_day7+1]),
                   c=[DAY_COLORS['2dpbm'],DAY_COLORS['7dpbm']],s=40,zorder=3)
        label=r.abbreviation or r.symbol or r.gene_id
        ax.set_title(str(label)+'\n'+r.gene_id,fontsize=8)
        ax.set(xticks=[2,7],xlabel='Day',ylabel='log2(mean CP10K + 1)')
    fig.suptitle(tissue.title()+' · '+short(focusct)+' · selected observed gene changes')
    fig.tight_layout();savefig(tissue+'_two_timepoint_gene_profiles')
    print('Program analysis complete:',tissue,len(names),'programs;',len(regs),'TF-by-type rows',flush=True)
pd.DataFrame(coverage).to_csv(TABLES/'gene_set_coverage.csv',index=False)
pd.DataFrame(summary).to_csv(TABLES/'temporal_program_scores.csv',index=False)
pd.DataFrame(program_sensitivity).to_csv(TABLES/'temporal_program_sensitivity.csv',index=False)
pd.DataFrame(overlaps).to_csv(TABLES/'program_candidate_gene_overlap.csv',index=False)
pd.concat(regulators,ignore_index=True).to_csv(TABLES/'candidate_transcription_factors.csv',index=False)
pd.concat(gene_panels,ignore_index=True).to_csv(TABLES/'displayed_gene_profiles.csv',index=False)
