"""Independent embeddings/clusters; author cell types retained as reference labels."""
from common import *
import scanpy as sc
from sklearn.metrics import adjusted_rand_score
from scipy import sparse

qc=pd.read_csv(TABLES/'input_reconciliation.csv')
fig,ax=plt.subplots(figsize=(8,4))
labels=qc.tissue+' · day '+qc.day.astype(str)
ax.bar(labels,qc.retained_cells,color=['#DC813A','#187F89']*2)
ax.set(ylabel='Author-retained cells',title='Four pooled libraries; one per tissue and time point')
for i,n in enumerate(qc.retained_cells):ax.text(i,n+200,f'{n:,}',ha='center',fontsize=9)
ax.set_ylim(0,qc.retained_cells.max()*1.16);savefig('01_retained_cells')
summary=[]
for tissue in ['midgut','fatbody']:
    import anndata as ad
    print('Exploring',tissue,flush=True)
    a=ad.read_h5ad(PROCESSED/(tissue+'_counts.h5ad'))
    a.obs['author_cell_type']=a.obs.author_cell_type.astype('category')
    a.obs['timepoint']=pd.Categorical(a.obs.timepoint,categories=['2dpbm','7dpbm'])
    a.layers['counts']=a.X.copy()
    sc.pp.normalize_total(a,target_sum=10000)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a,n_top_genes=2500,flavor='seurat')
    a.var.loc[a.var.mitochondrial,'highly_variable']=False
    sc.pp.pca(a,n_comps=30,mask_var='highly_variable',random_state=SEED,zero_center=True)
    sc.pp.neighbors(a,n_neighbors=20,n_pcs=30,random_state=SEED)
    sc.tl.umap(a,random_state=SEED,min_dist=0.3)
    sc.tl.leiden(a,resolution=0.6,random_state=SEED,flavor='igraph',n_iterations=2,key_added='independent_leiden')
    a.obs.to_csv(TABLES/(tissue+'_cell_metadata.csv.gz'))
    a.var.to_csv(TABLES/(tissue+'_gene_metadata.csv'))
    a.write_h5ad(PROCESSED/(tissue+'.h5ad'),compression='gzip')
    cats=list(a.obs.author_cell_type.cat.categories)
    palette=dict(zip(cats,sns.color_palette('tab20',len(cats))))
    xy=a.obsm['X_umap'];order=np.random.default_rng(SEED).permutation(a.n_obs)
    for kind,title in [('author_cell_type','Author reference cell types'),('timepoint','Time after bloodmeal'),('independent_leiden','Independent Leiden clusters')]:
        fig,ax=plt.subplots(figsize=(10.5 if kind=='author_cell_type' else 7.5,6))
        c=list(a.obs[kind].astype('category').cat.categories)
        pal=palette if kind=='author_cell_type' else DAY_COLORS if kind=='timepoint' else dict(zip(c,sns.color_palette('tab20',len(c))))
        for label in c:
            idx=order[a.obs[kind].to_numpy()[order]==label]
            ax.scatter(xy[idx,0],xy[idx,1],s=2,alpha=.65,c=[pal[label]],label=short(str(label)),rasterized=True,linewidths=0)
        ax.set(title=f'{tissue.title()} · {title}',xlabel='UMAP 1',ylabel='UMAP 2');ax.set_xticks([]);ax.set_yticks([])
        ax.legend(bbox_to_anchor=(1.01,1),loc='upper left',frameon=False,markerscale=4,fontsize=8)
        savefig(tissue+'_umap_'+kind)
    fig,axes=plt.subplots(1,3,figsize=(12,3.6))
    for ax,col,yl in zip(axes,['n_counts','n_genes','pct_mt'],['UMIs per cell','Detected genes','Mitochondrial UMI (%)']):
        sns.boxplot(data=a.obs,x='timepoint',y=col,hue='timepoint',palette=DAY_COLORS,legend=False,dodge=False,showfliers=False,ax=ax)
        ax.set(xlabel='',ylabel=yl)
        if col!='pct_mt':ax.set_yscale('log')
    fig.suptitle(tissue.title()+' · quality metrics of author-retained cells')
    fig.tight_layout();savefig(tissue+'_qc_metrics')
    tab=pd.crosstab(a.obs.author_cell_type,a.obs.timepoint)
    prop=tab.div(tab.sum(axis=0),axis=1)*100
    prop.to_csv(TABLES/(tissue+'_cell_type_percentages.csv'))
    fig,ax=plt.subplots(figsize=(8,5))
    prop.rename(index=short).plot.barh(ax=ax,color=[DAY_COLORS[x] for x in prop.columns])
    ax.set(xlabel='Percent of captured, retained cells',ylabel='',title=tissue.title()+' · observed composition')
    ax.legend(title='Time point',frameon=False);savefig(tissue+'_composition')
    cross=pd.crosstab(a.obs.independent_leiden,a.obs.author_cell_type)
    cross.to_csv(TABLES/(tissue+'_cluster_reference_overlap.csv'))
    fig,ax=plt.subplots(figsize=(11,6))
    sns.heatmap(cross.div(cross.sum(axis=1),axis=0).rename(columns=short),ax=ax,cmap='Blues',vmin=0,vmax=1,
                cbar_kws={'label':'Within-cluster fraction'})
    ax.set(title=tissue.title()+' · independent clusters vs author reference',xlabel='',ylabel='Leiden cluster')
    savefig(tissue+'_cluster_reference_overlap')
    # Descriptive reference markers: highest contrast in mean log-normalized expression.
    means=[];markers=[]
    for ct in cats:
        mask=a.obs.author_cell_type.eq(ct).to_numpy()
        m=np.asarray(a.X[mask].mean(axis=0)).ravel();bg=np.asarray(a.X[~mask].mean(axis=0)).ravel()
        pct=np.asarray((a.layers['counts'][mask]>0).mean(axis=0)).ravel()
        idx=np.argsort(np.where(pct>=.15,m-bg,-np.inf))[-5:][::-1]
        for i in idx:markers.append(dict(cell_type=ct,gene_id=a.var_names[i],mean_log1p=m[i],background_mean_log1p=bg[i],detection=pct[i]))
        means.append(m)
    md=pd.DataFrame(markers);md.to_csv(TABLES/(tissue+'_descriptive_reference_markers.csv'),index=False)
    genes=list(dict.fromkeys(md.groupby('cell_type',sort=False).head(2).gene_id))
    z=pd.DataFrame(np.array(means)[:,a.var_names.get_indexer(genes)],index=[short(x) for x in cats],columns=genes)
    z=(z-z.mean())/z.std().replace(0,1)
    fig,ax=plt.subplots(figsize=(max(10,len(genes)*.3),6))
    sns.heatmap(z,ax=ax,cmap='vlag',center=0,vmin=-2,vmax=2,cbar_kws={'label':'Across-type z-score'})
    ax.set(title=tissue.title()+' · descriptive reference markers',xlabel='Gene ID',ylabel='')
    savefig(tissue+'_marker_heatmap')
    summary.append(dict(tissue=tissue,cells=a.n_obs,genes=a.n_vars,reference_types=len(cats),
                        leiden_clusters=a.obs.independent_leiden.nunique(),
                        cluster_reference_ARI=adjusted_rand_score(a.obs.author_cell_type,a.obs.independent_leiden),
                        integration_applied=False,UMAP_input='Uncorrected log-normalized host counts'))
    print(summary[-1],flush=True)
dump('exploration_summary.json',summary)
