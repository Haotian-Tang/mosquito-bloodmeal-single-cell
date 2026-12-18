"""Secondary scope audit after the primary decomposition; no threshold tuning.

The original >=100-per-endpoint protocol remains primary. These additional
scopes quantify sensitivity to including sparsely captured reference populations.
No new robust-gene designation is created from these post-analysis checks.
"""
from common import *

dump('extension_scope_sensitivity_protocol.json',dict(
    status='Secondary exploratory check added after inspecting primary decomposition',
    cutoffs=[1,30,100],requirement='A type must meet cutoff at BOTH endpoints; absent types excluded',
    purpose='Check dependence on the common-compartment definition, especially rare high-expression populations',
    new_gene_discovery_thresholds=False,primary_protocol_unchanged=True))
rows=[];scope=[]
for tissue in ['midgut','fatbody']:
    a=load(tissue);ct=a.obs.author_cell_type.astype(str).to_numpy();day=a.obs.day.to_numpy()
    X=a.layers['counts'];total=np.asarray(X.sum(axis=1)).ravel();norm=X.multiply((10000/total)[:,None]).tocsr()
    tab=pd.crosstab(a.obs.author_cell_type,a.obs.day)
    for cutoff in [1,30,100]:
        names=sorted(tab.index[(tab[2]>=cutoff)&(tab[7]>=cutoff)].astype(str));keep=np.isin(ct,names)
        p=[];m=[]
        for d in [2,7]:
            nums=np.array([np.sum((ct==k)&(day==d)) for k in names])
            p.append(nums/nums.sum())
            m.append(np.vstack([np.asarray(norm[(ct==k)&(day==d)].mean(axis=0)).ravel() for k in names]))
            scope.append(dict(tissue=tissue,min_cells=cutoff,day=d,reference_types=len(names),
                included_cells=int(nums.sum()),all_cells=int(sum(day==d)),coverage=nums.sum()/sum(day==d)))
        p2,p7=p;m2,m7=m;u=p2@m2;v=p7@m7
        C=((p7-p2)[:,None]*(m7+m2)/2).sum(axis=0)
        W=((p7+p2)[:,None]*(m7-m2)/2).sum(axis=0)
        assert np.max(np.abs(C+W-(v-u)))<1e-7
        standard2=(p2+p7)/2@m2;standard7=(p2+p7)/2@m7
        rows.append(pd.DataFrame(dict(tissue=tissue,min_cells=cutoff,gene_id=a.var_names,
             observed_mean_day2=u,observed_mean_day7=v,composition_component=C,within_type_component=W,
             observed_log2_ratio=np.log2((v+1)/(u+1)),standardized_log2_ratio=np.log2((standard7+1)/(standard2+1)))))
pd.concat(rows,ignore_index=True).to_csv(TABLES/'extension_scope_sensitivity_all_genes.csv.gz',index=False)
pd.DataFrame(scope).to_csv(TABLES/'extension_scope_sensitivity_coverage.csv',index=False)

# Examples chosen after primary results; retain full matrices so selection is visible.
selected=[('midgut','AAEL000549','Fibulin 1 annotation'),('fatbody','AAEL008658','Leucine-rich immune protein'),
          ('fatbody','AAEL023187','Uncharacterized gene')]
draws=pd.read_csv(TABLES/'extension_exact_depth_draws.csv.gz')
records=[]
fig,axes=plt.subplots(1,3,figsize=(13.5,4.3))
for ax,(tissue,gene,label) in zip(axes,selected):
    b=pd.read_csv(TABLES/(tissue+'_composition_state_decomposition.csv.gz')).set_index('gene_id')
    r=b.loc[gene];d=draws[draws.tissue.eq(tissue)&draws.gene_id.eq(gene)]
    observed=[r.observed_log2_ratio];standard=[r.standardized_log2_ratio]
    for target in [500,1000]:
        q=d[d.target==target]
        observed.append(q.observed_log2_ratio.median());standard.append(q.standardized_log2_ratio.median())
    for i,name in enumerate(['Original','Exact 500','Exact 1000']):
        records.append(dict(tissue=tissue,gene_id=gene,label=label,method=name,observed_log2_ratio=observed[i],standardized_log2_ratio=standard[i]))
    ax.bar(np.arange(3)-.18,observed,.36,color='#D7833D',label='Observed mixture')
    ax.bar(np.arange(3)+.18,standard,.36,color='#187F89',label='Fixed composition')
    ax.axhline(0,color='#7B8C89',lw=.8)
    ax.set(xticks=np.arange(3),xticklabels=['Original','500 UMIs','1000 UMIs'],
           ylabel='Observed log2 expression ratio (day 7 / day 2)',title=tissue.title()+' · '+gene+'\n'+label)
    ax.tick_params(axis='x',labelrotation=15)
handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,ncol=2,loc='upper center',frameon=False,bbox_to_anchor=(.5,1.05))
fig.tight_layout();savefig('extension_selected_examples_depth')
pd.DataFrame(records).to_csv(TABLES/'extension_selected_examples_depth.csv',index=False)
counts=pd.read_csv(TABLES/'extension_cell_type_contributions.csv.gz')
q=counts[counts.tissue.eq('fatbody')&counts.gene_id.eq('AAEL008658')].copy()
q['abs_total']=q.composition_contribution.abs()+q.within_type_contribution.abs()
q=q.nlargest(6,'abs_total').sort_values('abs_total')
fig,ax=plt.subplots(figsize=(9,4.5))
show=q.set_index('cell_type')[['composition_contribution','within_type_contribution']].rename(index=short)
show.columns=['Captured composition','Within reference type'];show.plot.barh(ax=ax,color=['#D7833D','#187F89'])
ax.axvline(0,color='#7B8C89',lw=.8);ax.set(title='AAEL008658 · which reference populations contribute?',
    xlabel='Signed contribution to observed mean change (CP10K)',ylabel='')
ax.legend(frameon=False);savefig('extension_immune_gene_contributors')
print('Secondary compartment-scope audit and selected-gene figures complete.')
