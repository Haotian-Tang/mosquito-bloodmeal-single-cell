"""Exploratory states within author-labelled captured fat-body granulocytes.

This is descriptive clustering of one pooled library per day. State-marker
effects, associations and technical draws never supply biological DE inference.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import textwrap

ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/revision_matplotlib'))
os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.cache/numba'))
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ.setdefault(key,'4')
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

SEED=42
RESOLUTION=.4
DEPTH=1000
SEEDS=[17,29,43,71,101]
PANEL=['AAEL017132','AAEL000200','AAEL008658','AAEL019650','AAEL013656']
PROTOCOL={
    'version':1,
    'scope':'Only inherited Hemocyte_Granulocyte cells from both original fat-body libraries',
    'purpose':'Describe expression heterogeneity within a shared reference type and audit its association with day/library and depth',
    'normalization':'Per-cell host counts to 10000, log1p for clustering; no scaling, regression or day integration',
    'embedding':{'HVG':1500,'HVG_method':'Seurat dispersion','exclude_mitochondrial_HVG':True,
                 'PCs':20,'neighbors':15,'UMAP_min_dist':.4,'seed':SEED},
    'Leiden':{'resolution':RESOLUTION,'seed':SEED,'implementation':'igraph','iterations':2},
    'stability':'Same original graph at resolutions 0.3 and 0.5, and original resolution at seed17; report ARI to primary labels',
    'marker_units':'Linear mean per-cell CP10K, detection fractions, and +1-pseudocount log2 state-versus-other captured granulocyte ratios',
    'marker_eligibility':'State detection >=20%, state minus other detection >=10 percentage points, mean CP10K >=0.5, ratio >=0.5, informative source annotation; mitochondrial genes excluded',
    'within_day_check':'Compare each state with other captured granulocytes separately within each library only when both groups have >=30 cells; no p-values',
    'marker_panel':'Two eligible annotated markers per state, preferring positive directions in both assessable days when available; rank effect then detection difference then ID. Append previous immune panel and published NimB2/SPARC reference markers, keeping all reasons in CSV.',
    'depth_check':{'target':DEPTH,'seeds':SEEDS,'sampling':'Exact multivariate hypergeometric within each eligible cell',
                   'profile_labels':'Fixed original states for all five draws',
                   'clustering_check':'First draw only: original fixed HVG panel, re-fit 20PC/15-neighbor graph and Leiden0.4, no UMAP; report ARI'},
    'associations':'Descriptive NMI and Cramer V for state/day, variance fraction of log UMI between states and PC/depth Pearson correlations; no population tests',
    'inference':{'pvalues':False,'FDR':False,'biological_confidence_intervals':False,
                 'validated_cell_types':False,'trajectory':False,'independent_replicates':False},
    'annotation_source':'Frozen data/gene_annotation.csv extracted from the source article supplemental tables',
    'limitations':['Day and library are confounded.','Clustering stability does not establish biological states.',
                   'Marker ranking on the same clustered data is descriptive and circular as validation.',
                   'Fixed-state depth checks do not prove cell identities or remove day/library effects.']}

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for x in iter(lambda:f.read(2**20),b''):h.update(x)
    return h.hexdigest()

def fit_graph(a, hvg=None, make_umap=True):
    sc.pp.normalize_total(a,target_sum=10000)
    sc.pp.log1p(a)
    if hvg is None:
        sc.pp.highly_variable_genes(a,n_top_genes=1500,flavor='seurat')
        a.var.loc[a.var.mitochondrial.astype(bool),'highly_variable']=False
    else:
        a.var['highly_variable']=hvg
    sc.pp.pca(a,n_comps=20,mask_var='highly_variable',random_state=SEED,zero_center=True)
    sc.pp.neighbors(a,n_neighbors=15,n_pcs=20,random_state=SEED)
    sc.tl.leiden(a,resolution=RESOLUTION,random_state=SEED,flavor='igraph',n_iterations=2,key_added='primary_leiden')
    if make_umap:sc.tl.umap(a,min_dist=.4,random_state=SEED)

def exact_counts(C,target,seed):
    rng=np.random.default_rng(seed)
    indptr=[0];indices=[];data=[]
    for i in range(C.shape[0]):
        lo,hi=C.indptr[i:i+2]
        values=C.data[lo:hi].astype(np.int64)
        draw=rng.multivariate_hypergeometric(values,target)
        keep=draw>0
        indices.extend(C.indices[lo:hi][keep]);data.extend(draw[keep]);indptr.append(len(indices))
    matched=sparse.csr_matrix((np.asarray(data,dtype=np.int32),np.asarray(indices,dtype=np.int32),np.asarray(indptr,dtype=np.int32)),shape=C.shape)
    assert np.all(np.asarray(matched.sum(axis=1)).ravel()==target)
    return matched

def label(row):
    alias=next((str(row.get(c,'')) for c in ['abbreviation','symbol'] if str(row.get(c,'')) not in ['','-','nan']), '')
    if not alias:alias=textwrap.shorten(str(row.get('description','')).strip().rstrip(','),width=29,placeholder='…')
    return f'{alias}\n{row.name}' if alias else str(row.name)

def render_main_dotplot(root,a):
    """Wide version of the same display values; no data or label changes."""
    out=root/'results/revision'
    genes=['AAEL006138','AAEL010434','AAEL015163','AAEL001704','AAEL017132','AAEL000200','AAEL008658','AAEL019650']
    names=['Vg','vit-A','Cuticle','CPLCA3','LYSC4','VLG-1','LRIM16','NimB2']
    state=a.obs.exploratory_state.astype(str).to_numpy()
    states=sorted(set(state),key=lambda x:int(x[1:]))
    C=a.layers['counts'].tocsr();ix=a.var_names.get_indexer(genes)
    means=np.vstack([np.asarray(a.X[state==s][:,ix].mean(axis=0)).ravel() for s in states]).T
    frac=np.vstack([np.asarray((C[state==s][:,ix]>0).mean(axis=0)).ravel() for s in states]).T
    scale=(means-means.min(axis=1,keepdims=True))/np.maximum(means.max(axis=1,keepdims=True)-means.min(axis=1,keepdims=True),1e-12)
    plt.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42})
    fig=plt.figure(figsize=(14,5.2))
    ax=fig.add_axes([.075,.43,.74,.52])
    xx,yy=np.meshgrid(np.arange(len(genes)),np.arange(len(states)))
    im=ax.scatter(xx.ravel(),yy.ravel(),s=18+400*frac.T.ravel(),c=scale.T.ravel(),cmap='viridis',vmin=0,vmax=1,edgecolors='#A7B4BC',linewidths=.4)
    ax.set_xticks(range(len(genes)),[f'{name}\n{g}' for name,g in zip(names,genes)],fontsize=18,rotation=35,ha='right',rotation_mode='anchor')
    ax.set_yticks(range(len(states)),states,fontsize=19)
    ax.invert_yaxis();ax.set_xlim(-.5,len(genes)-.5);ax.set_ylim(len(states)-.5,-.5)
    ax.set_ylabel('Provisional state',fontsize=18)
    ax.spines[['top','right']].set_visible(False)
    cb=fig.colorbar(im,cax=fig.add_axes([.85,.40,.017,.5]))
    cb.set_label('Scaled mean log1p CP10K\nwithin each gene',fontsize=16,labelpad=12)
    cb.ax.tick_params(labelsize=15)
    handles=[ax.scatter([],[],s=18+400*v,color='#889DA5',edgecolors='#A7B4BC',label=f'{int(v*100)}%') for v in [.2,.5,.8]]
    fig.legend(handles=handles,title='Detected cells',loc='lower left',bbox_to_anchor=(.84,.015),ncol=1,frameon=False,
               fontsize=16,title_fontsize=16,handletextpad=1.1,labelspacing=.8)
    for ext in ['png','svg']:fig.savefig(out/('granulocyte_state_dotplot_main.'+ext),dpi=240,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def additional_state_checks(root,a):
    """Post-exploration display and estimability checks, explicitly labelled."""
    out=root/'results/revision';prov=root/'provenance'
    C=sparse.csr_matrix(a.layers['counts'],dtype=np.int32)
    total=np.asarray(C.sum(axis=1)).ravel()
    state=a.obs.exploratory_state.astype(str).to_numpy();day=a.obs.day.to_numpy()
    states=sorted(set(state),key=lambda x:int(x[1:]))
    display_genes=['AAEL006138','AAEL010434','AAEL015163','AAEL001704','AAEL017132','AAEL000200','AAEL008658','AAEL019650']
    panel=['AAEL017132','AAEL000200','AAEL008658','AAEL019650','AAEL015163','AAEL001704']
    protocol={'scope':'Post-exploration follow-up to the primary numeric states, not preregistered',
              'state_common_scope':'Require >=30 captured cells in each state at both days; zero common-state coverage means no temporal state-mixture estimate',
              'missing_state_rule':'Do not replace an unobserved state expression mean by zero or extrapolate cross-day identity',
              'same_library_contrast':'G2 versus G1 among Day7 cells only; descriptive, no between-library inference',
              'same_library_panel':panel,'display_panel':display_genes,
              'display_selection':'Vitellogenin/cuticle-associated transcripts identified after inspecting state markers, plus the previous immune panel and published NimB2 reference marker. This display is not independent validation.',
              'depth':'Exact 1000-UMI joint marginal of six selected counts and all other host counts as one remainder category, five seeds17/29/43/71/101; fixed original state labels',
              'technical_draw_relation':'New selected-panel draws are not claimed to reproduce the full-matrix sampling bitstream',
              'inference':False,'claim':'No new subtype, cell transition, validated state or diagnosis of ambient RNA/co-isolation'}
    (prov/'revision_cell_states_followup_protocol.json').write_text(json.dumps(protocol,indent=2))
    n=pd.crosstab(state,day).reindex(index=states,columns=[2,7],fill_value=0)
    common=n.index[(n[2]>=30)&(n[7]>=30)].tolist()
    coverage={str(t):float(np.isin(state,common)[day==t].mean()) for t in [2,7]}
    nselected=a.var_names.get_indexer(panel);assert (nselected>=0).all()
    mixture=[]
    if not common:
        for gene in panel:
            mixture.append({'gene_id':gene,'status':'not_estimable_no_shared_states','common_state_threshold':30,
                            'common_states':0,'day2_coverage':coverage['2'],'day7_coverage':coverage['7'],
                            'composition_component':None,'within_state_component':None,'fixed_state_log2_ratio':None,
                            'reason':'Each original state occurs in only one day/library; state means in the other library are unobserved, not zero.'})
    else:
        def account(matrix,original_totals,method,seed=0):
            means=[];props=[]
            for t in [2,7]:
                celln=np.array([np.sum((state==s)&(day==t)) for s in common],float)
                props.append(celln/celln.sum())
                means.append(np.array([np.asarray(matrix[(state==s)&(day==t)][:,nselected].multiply((10000/original_totals[(state==s)&(day==t)])[:,None]).mean(axis=0)).ravel() for s in common]))
            p,q=props;m,v=means
            comp=np.sum((q-p)[:,None]*(m+v)/2,axis=0)
            within=np.sum((p+q)[:,None]*(v-m)/2,axis=0)
            midpoint=(p+q)/2;fixed2=midpoint@m;fixed7=midpoint@v
            for j,gene in enumerate(panel):mixture.append({'gene_id':gene,'method':method,'seed':seed,'status':'descriptive_common_state_accounting',
                'common_state_threshold':30,'common_states':len(common),'day2_coverage':coverage['2'],'day7_coverage':coverage['7'],
                'composition_component':comp[j],'within_state_component':within[j],
                'fixed_state_log2_ratio':np.log2((fixed7[j]+1)/(fixed2[j]+1))})
        account(C,total,'Original')
        for seed in SEEDS:
            matched=exact_counts(C,1000,seed)
            account(matched,np.full(len(a),1000),'Exact1000',seed)
    pd.DataFrame(mixture).to_csv(out/'granulocyte_state_temporal_mixture_estimability.csv',index=False)
    scope={'minimum_cells_per_state_day':30,'common_states':common,'coverage':coverage,
           'temporal_state_mixture_estimable':bool(common),'unobserved_state_means_imputed':False,
           'reason':'No state is represented in both libraries.' if not common else 'Restricted common-state scope only.'}
    (prov/'revision_cell_states_mixture_scope.json').write_text(json.dumps(scope,indent=2))

    same=(day==7)&np.isin(state,['G1','G2'])
    assert np.sum(same)==2554 and (total[same]>=1000).all()
    x=C[same][:,nselected].toarray().astype(np.int64)
    t=total[same].astype(np.int64);labels=state[same]
    records=[]
    def summarize(values,depth,method,seed=0):
        m1=labels=='G1';m2=labels=='G2'
        mu1=(values[m1]*(10000/depth[m1,None])).mean(axis=0)
        mu2=(values[m2]*(10000/depth[m2,None])).mean(axis=0)
        f1=(values[m1]>0).mean(axis=0);f2=(values[m2]>0).mean(axis=0)
        for j,gene in enumerate(panel):records.append({'gene_id':gene,'contrast':'Day7 G2 versus G1 only','method':method,'seed':seed,
                'n_G1':int(m1.sum()),'n_G2':int(m2.sum()),'mean_CP10K_G1':mu1[j],'mean_CP10K_G2':mu2[j],
                'fraction_detected_G1':f1[j],'fraction_detected_G2':f2[j],
                'log2_ratio_G2_vs_G1':float(np.log2((mu2[j]+1)/(mu1[j]+1)))})
    summarize(x,t,'Original')
    cats=np.column_stack([x,t-x.sum(axis=1)])
    assert (cats>=0).all()
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        draw=np.vstack([rng.multivariate_hypergeometric(v,1000) for v in cats])
        assert np.all(draw.sum(axis=1)==1000)
        summarize(draw[:,:len(panel)],np.full(len(draw),1000),'Exact1000',seed)
    results=pd.DataFrame(records);results.to_csv(out/'granulocyte_day7_G2_vs_G1_depth_draws.csv',index=False)
    original=results[results.method=='Original'].set_index('gene_id')
    rare=results[results.method=='Exact1000'].copy()
    rare['direction_agreement']=np.sign(rare.log2_ratio_G2_vs_G1)==np.sign(rare.gene_id.map(original.log2_ratio_G2_vs_G1))
    summary=rare.groupby('gene_id').agg(median_exact1000_log2_ratio=('log2_ratio_G2_vs_G1','median'),
                                       exact1000_direction_agreement=('direction_agreement','mean')).join(original).reset_index()
    summary.to_csv(out/'granulocyte_day7_G2_vs_G1_summary.csv',index=False)

    plt.rcParams.update({'font.size':17,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
    palette=dict(zip(states,plt.get_cmap('tab10').colors))
    def save(fig,name):
        for ext in ['png','svg']:fig.savefig(out/(name+'.'+ext),dpi=240,bbox_inches='tight',facecolor='white')
        plt.close(fig)
    xy=a.obsm['X_umap'];order=np.random.default_rng(SEED).permutation(len(a))
    fig,axes=plt.subplots(1,2,figsize=(12,5),sharex=True,sharey=True)
    for s in states:
        ix=order[state[order]==s]
        axes[0].scatter(xy[ix,0],xy[ix,1],s=11,color=palette[s],alpha=.8,linewidths=0,rasterized=True)
        center=np.median(xy[state==s],axis=0)
        axes[0].text(*center,s,ha='center',va='center',weight='bold',fontsize=17,bbox={'facecolor':'white','alpha':.8,'edgecolor':'none','pad':2})
    for t,color in [(2,'#DC813A'),(7,'#187F89')]:
        ix=order[day[order]==t]
        axes[1].scatter(xy[ix,0],xy[ix,1],s=11,color=color,alpha=.8,linewidths=0,rasterized=True)
    axes[0].set_title('Exploratory states',fontsize=18);axes[1].set_title('Day / library',fontsize=18)
    for ax in axes:ax.set_xlabel('UMAP 1',fontsize=17);ax.set_xticks([]);ax.set_yticks([])
    axes[0].set_ylabel('UMAP 2',fontsize=17)
    axes[0].legend(handles=[Patch(color=palette[s],label=s) for s in states],loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3,frameon=False,fontsize=16)
    axes[1].legend(handles=[Patch(color='#DC813A',label='Day 2'),Patch(color='#187F89',label='Day 7')],loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2,frameon=False,fontsize=16)
    fig.tight_layout(w_pad=2.1);save(fig,'granulocyte_state_umap_main')

    render_main_dotplot(root,a)
    revised=json.loads((prov/'revision_cell_states_summary.json').read_text())
    revised['state_temporal_mixture']=scope
    revised['within_Day7_G2_vs_G1']=summary.to_dict('records')
    revised['program_annotation_caution']='Vitellogenin- and cuticle-associated transcripts motivate checks for biological expression, ambient RNA or co-isolation; these data do not diagnose their source or establish a new subtype.'
    (prov/'revision_cell_states_summary.json').write_text(json.dumps(revised,indent=2))
    print('State follow-up: temporal common states',len(common),'coverage',coverage,
          '; day7 six-gene direction agreement',summary.exact1000_direction_agreement.tolist(),flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=ROOT)
    ap.add_argument('--postprocess-only',action='store_true',help='Use the existing original-state h5ad for additional display and estimability checks')
    ap.add_argument('--main-dotplot-only',action='store_true',help='Redraw only the wide main display; no scientific table changes')
    args=ap.parse_args();root=args.root.resolve()
    out=root/'results/revision';out.mkdir(parents=True,exist_ok=True)
    prov=root/'provenance';prov.mkdir(exist_ok=True)
    if args.main_dotplot_only:
        render_main_dotplot(root,ad.read_h5ad(out/'granulocyte_exploratory_states.h5ad'))
        return
    if args.postprocess_only:
        additional_state_checks(root,ad.read_h5ad(out/'granulocyte_exploratory_states.h5ad'))
        return
    protocol=prov/'revision_cell_states_protocol.json'
    if protocol.exists():assert json.loads(protocol.read_text())==PROTOCOL,'Version the protocol before altering analysis rules.'
    else:protocol.write_text(json.dumps(PROTOCOL,indent=2))
    path=root/'data/processed/fatbody_counts.h5ad'
    allcells=ad.read_h5ad(path)
    a=allcells[allcells.obs.author_cell_type.eq('Hemocyte_Granulocyte')].copy()
    del allcells
    C=sparse.csr_matrix(a.X,dtype=np.int32);C.sort_indices()
    total=np.asarray(C.sum(axis=1)).ravel()
    assert len(a)==3683 and np.array_equal(a.obs.groupby('day',observed=True).size().reindex([2,7]).to_numpy(),[1129,2554])
    assert (total>0).all() and (C.data>=0).all()
    a.layers['counts']=C.copy()
    a.obs['original_host_UMIs']=total
    a.obs['original_detected_genes']=np.diff(C.indptr)
    print('Fitting granulocyte-only graph',a.shape,flush=True)
    fit_graph(a)
    primary=a.obs.primary_leiden.astype(str).to_numpy()
    states=['G'+str(x) for x in sorted(set(primary),key=int)]
    state=np.array(['G'+x for x in primary])
    a.obs['exploratory_state']=pd.Categorical(state,categories=states,ordered=True)
    day=a.obs.day.to_numpy()
    checks=[]
    for res,seed,name in [(.3,42,'resolution_0.3'),(.5,42,'resolution_0.5'),(.4,17,'seed_17')]:
        key='stability_'+name.replace('.','_')
        sc.tl.leiden(a,resolution=res,random_state=seed,flavor='igraph',n_iterations=2,key_added=key)
        labels=a.obs[key].astype(str)
        checks.append({'comparison':name,'clusters':labels.nunique(),'ARI_to_original':float(adjusted_rand_score(primary,labels)),
                       'scope':'Same original graph; operational sensitivity, not biological validation'})

    cp=C.multiply((10000/total)[:,None]).tocsr()
    detections=(C>0).tocsr()
    annotation=pd.read_csv(root/'data/gene_annotation.csv').fillna('').drop_duplicates('gene_id').set_index('gene_id')
    ann=annotation.reindex(a.var_names).fillna('')
    ann.index.name='gene_id'
    mt=a.var.mitochondrial.astype(bool).to_numpy()
    annotated=(ann.abbreviation.str.strip().ne('')|ann.symbol.str.strip().ne('')|
               (ann.description.str.strip().ne('')&~ann.description.str.contains('hypothetical|uncharacterized|unknown|unspecified',case=False,regex=True))).to_numpy()
    rows=[];state_rows=[]
    for s in states:
        mask=state==s;other=~mask
        mean=np.asarray(cp[mask].mean(axis=0)).ravel();rest=np.asarray(cp[other].mean(axis=0)).ravel()
        frac=np.asarray(detections[mask].mean(axis=0)).ravel();restfrac=np.asarray(detections[other].mean(axis=0)).ravel()
        effect=np.log2((mean+1)/(rest+1))
        df=ann.copy()
        df['state']=s;df['n_state']=int(mask.sum());df['n_other']=int(other.sum())
        df['mean_CP10K_state']=mean;df['mean_CP10K_other']=rest
        df['fraction_detected_state']=frac;df['fraction_detected_other']=restfrac
        df['detection_difference']=frac-restfrac
        df['state_vs_other_log2_ratio']=effect
        df['eligible_marker']=(frac>=.2)&((frac-restfrac)>=.1)&(mean>=.5)&(effect>=.5)&annotated&~mt
        assess=[];directions=[]
        for t in [2,7]:
            m=mask&(day==t);r=other&(day==t)
            ok=int(m.sum())>=30 and int(r.sum())>=30
            assess.append(ok)
            if ok:
                z=np.log2((np.asarray(cp[m].mean(axis=0)).ravel()+1)/(np.asarray(cp[r].mean(axis=0)).ravel()+1))
            else:z=np.full(a.n_vars,np.nan)
            df[f'n_state_day{t}']=int(m.sum());df[f'n_other_day{t}']=int(r.sum())
            df[f'within_day{t}_state_vs_other_log2_ratio']=z
            directions.append(z>0)
            state_rows.append({'state':s,'day':t,'cells':int(m.sum()),'fraction_of_day_granulocytes':float(m.sum()/(day==t).sum()),
                               'fraction_day7_within_state':float((mask&(day==7)).sum()/mask.sum()),
                               'median_host_UMIs':float(np.median(total[m])) if m.any() else None,
                               'median_detected_genes':float(np.median(a.obs.original_detected_genes.to_numpy()[m])) if m.any() else None})
        df['both_days_assessable']=all(assess)
        df['positive_within_both_days']=all(assess)&directions[0]&directions[1]
        rows.append(df.reset_index())
    markers=pd.concat(rows,ignore_index=True)
    markers.to_csv(out/'granulocyte_state_all_marker_effects.csv.gz',index=False)
    state_table=pd.DataFrame(state_rows)
    state_table.to_csv(out/'granulocyte_state_day_counts_and_depth.csv',index=False)
    selected=[]
    for s in states:
        candidates=markers[markers.state.eq(s)&markers.eligible_marker].sort_values(
            ['positive_within_both_days','state_vs_other_log2_ratio','detection_difference','gene_id'],ascending=[False,False,False,True])
        chosen=candidates.head(2).copy()
        chosen['selection_reason']='Top eligible annotated state marker; positive within both days preferred when assessable'
        selected.append(chosen)
    selected=pd.concat(selected,ignore_index=True)
    selected.to_csv(out/'granulocyte_state_selected_markers.csv',index=False)
    genes=list(dict.fromkeys(selected.gene_id.tolist()+PANEL))
    gix=a.var_names.get_indexer(genes);assert (gix>=0).all()
    # Fixed state profiles of the display panel, including all original cells.
    profile=[]
    for s in states:
        m=state==s
        mean=np.asarray(cp[m][:,gix].mean(axis=0)).ravel()
        logmean=np.asarray(a.X[m][:,gix].mean(axis=0)).ravel()
        det=np.asarray(detections[m][:,gix].mean(axis=0)).ravel()
        for j,gene in enumerate(genes):profile.append({'state':s,'gene_id':gene,'mean_CP10K':float(mean[j]),'mean_log1p_CP10K':float(logmean[j]),'fraction_detected':float(det[j])})
    profiles=pd.DataFrame(profile);profiles.to_csv(out/'granulocyte_state_panel_profiles.csv',index=False)

    eligible=total>=DEPTH
    qC=C[eligible].copy();qstate=state[eligible]
    tech=[]
    print('Exact 1000-UMI matching, five seeds',flush=True)
    for seed in SEEDS:
        matched=exact_counts(qC,DEPTH,seed)
        norm=matched.astype(float)*(10000/DEPTH)
        for s in states:
            m=qstate==s;r=~m
            mean=np.asarray(norm[m][:,gix].mean(axis=0)).ravel()
            other=np.asarray(norm[r][:,gix].mean(axis=0)).ravel()
            det=np.asarray((matched[m][:,gix]>0).mean(axis=0)).ravel()
            for j,gene in enumerate(genes):tech.append({'state':s,'gene_id':gene,'seed':seed,'target':DEPTH,'n_state_cells':int(m.sum()),
                    'mean_CP10K':float(mean[j]),'fraction_detected':float(det[j]),'state_vs_other_log2_ratio':float(np.log2((mean[j]+1)/(other[j]+1)))})
        if seed==SEEDS[0]:
            rare=ad.AnnData(X=matched.copy(),obs=a.obs.loc[eligible].copy(),var=a.var.copy())
            fit_graph(rare,hvg=a.var.highly_variable.to_numpy(),make_umap=False)
            rare_labels=rare.obs.primary_leiden.astype(str).to_numpy()
            checks.append({'comparison':'exact_1000_seed17_refit_graph','clusters':len(set(rare_labels)),
                           'ARI_to_original':float(adjusted_rand_score(primary[eligible],rare_labels)),
                           'scope':'Re-fit PCA/neighbors/Leiden with original HVGs on one exact-depth draw; not biological replication'})
            pd.DataFrame({'cell_id':a.obs_names[eligible],'original_state':qstate,'depth_refit_cluster':rare_labels}).to_csv(out/'granulocyte_state_depth_refit_assignments.csv',index=False)
            del rare
    draws=pd.DataFrame(tech);draws.to_csv(out/'granulocyte_state_depth_panel_draws.csv',index=False)
    depth_summary=draws.groupby(['state','gene_id'],as_index=False).agg(
        median_mean_CP10K=('mean_CP10K','median'),median_fraction_detected=('fraction_detected','median'),
        median_state_vs_other_log2_ratio=('state_vs_other_log2_ratio','median'),
        positive_direction_fraction=('state_vs_other_log2_ratio',lambda z:float((z>0).mean())))
    depth_summary.to_csv(out/'granulocyte_state_depth_panel_summary.csv',index=False)
    marker_check=selected.merge(depth_summary,on=['state','gene_id'],how='left')
    marker_check.to_csv(out/'granulocyte_state_selected_marker_depth_checks.csv',index=False)
    pd.DataFrame(checks).to_csv(out/'granulocyte_state_clustering_sensitivity.csv',index=False)

    contingency=pd.crosstab(state,day).reindex(states).to_numpy()
    expected=contingency.sum(axis=1,keepdims=True)*contingency.sum(axis=0,keepdims=True)/contingency.sum()
    chi=float(((contingency-expected)**2/expected).sum())
    cramerv=float(np.sqrt(chi/(contingency.sum()*min(contingency.shape[0]-1,contingency.shape[1]-1))))
    logumi=np.log1p(total)
    ss_total=float(((logumi-logumi.mean())**2).sum())
    ss_between=float(sum((state==s).sum()*(logumi[state==s].mean()-logumi.mean())**2 for s in states))
    association={'state_day_NMI':float(normalized_mutual_info_score(state,day)),
                 'state_day_Cramers_V':cramerv,'log_UMI_between_state_variance_fraction':ss_between/ss_total,
                 'PC1_log_UMI_correlation':float(np.corrcoef(a.obsm['X_pca'][:,0],logumi)[0,1]),
                 'PC2_log_UMI_correlation':float(np.corrcoef(a.obsm['X_pca'][:,1],logumi)[0,1]),
                 'interpretation':'Descriptive associations in captured cells; day and library cannot be separated. No p-values.'}
    (prov/'revision_cell_states_associations.json').write_text(json.dumps(association,indent=2))

    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
    palette=dict(zip(states,plt.get_cmap('tab10').colors))
    def save(fig,name):
        for ext in ['png','svg']:fig.savefig(out/(name+'.'+ext),dpi=240,bbox_inches='tight',facecolor='white')
        plt.close(fig)
    xy=a.obsm['X_umap'];order=np.random.default_rng(SEED).permutation(len(a))
    fig,axes=plt.subplots(1,3,figsize=(12.8,4.7),sharex=True,sharey=True)
    for ax,t in zip(axes,[None,2,7]):
        mask=np.ones(len(a),bool) if t is None else day==t
        if t is not None:ax.scatter(xy[:,0],xy[:,1],s=5,c='#E8E8E8',linewidths=0,rasterized=True)
        for s in states:
            ix=order[(state[order]==s)&mask[order]]
            ax.scatter(xy[ix,0],xy[ix,1],s=8,color=palette[s],alpha=.8,linewidths=0,label=s,rasterized=True)
            if t is None:
                center=np.median(xy[state==s],axis=0)
                ax.text(*center,s,ha='center',va='center',weight='bold',fontsize=10,bbox={'facecolor':'white','alpha':.75,'edgecolor':'none','pad':1.5})
        ax.set_title(('All granulocytes' if t is None else f'Day {t}')+f'  n={int(mask.sum()):,}')
        ax.set_xlabel('UMAP 1');ax.set_xticks([]);ax.set_yticks([])
    axes[0].set_ylabel('UMAP 2')
    axes[0].legend(handles=[Patch(color=palette[s],label=s) for s in states],loc='upper center',bbox_to_anchor=(1.7,-.12),ncol=min(8,len(states)),frameon=False)
    fig.suptitle('Exploratory states within author-labelled fat-body granulocytes',y=1.02,fontsize=14)
    fig.text(.02,-.07,'Shared unintegrated coordinates. Numeric states are provisional. Each day represents one pooled library.',fontsize=10)
    fig.tight_layout();save(fig,'granulocyte_state_umap_split_by_day')

    fig,axes=plt.subplots(1,2,figsize=(11.6,4.3),gridspec_kw={'width_ratios':[.85,1.3]})
    fractions=state_table.pivot(index='state',columns='day',values='fraction_of_day_granulocytes').reindex(states)
    bottom=np.zeros(2)
    for s in states:
        vals=fractions.loc[s,[2,7]].to_numpy()*100
        axes[0].bar([0,1],vals,bottom=bottom,color=palette[s],width=.56,label=s)
        for j,v in enumerate(vals):
            if v>=8:axes[0].text(j,bottom[j]+v/2,f'{v:.0f}%',ha='center',va='center',fontsize=10,color='white')
        bottom+=vals
    axes[0].set_xticks([0,1],['Day 2','Day 7']);axes[0].set_ylabel('Fraction of captured granulocytes (%)')
    axes[0].set_ylim(0,100);axes[0].set_title('Captured state composition')
    for j,s in enumerate(states):
        for t,dx,color in [(2,-.16,'#DC813A'),(7,.16,'#187F89')]:
            v=total[(state==s)&(day==t)]
            if not len(v):continue
            bp=axes[1].boxplot([v],positions=[j+dx],widths=.26,showfliers=False,patch_artist=True,manage_ticks=False,
                               medianprops={'color':'#222222','linewidth':1.1})
            bp['boxes'][0].set_facecolor(color)
    axes[1].set_xticks(range(len(states)),states);axes[1].set_yscale('log');axes[1].set_ylabel('Original host UMIs per cell')
    axes[1].set_title('Depth distributions within state and day')
    axes[1].legend(handles=[Patch(color='#DC813A',label='Day 2'),Patch(color='#187F89',label='Day 7')],frameon=False)
    fig.tight_layout();save(fig,'granulocyte_state_composition_and_depth')

    matrix=profiles.pivot(index='gene_id',columns='state',values='mean_log1p_CP10K').reindex(index=genes,columns=states)
    dmatrix=profiles.pivot(index='gene_id',columns='state',values='fraction_detected').reindex(index=genes,columns=states)
    scaled=matrix.sub(matrix.min(axis=1),axis=0).div((matrix.max(axis=1)-matrix.min(axis=1)).replace(0,1),axis=0)
    fig,ax=plt.subplots(figsize=(8.8,max(4.8,len(genes)*.37)))
    xx,yy=np.meshgrid(np.arange(len(states)),np.arange(len(genes)))
    im=ax.scatter(xx.ravel(),yy.ravel(),s=8+220*dmatrix.to_numpy().ravel(),c=scaled.to_numpy().ravel(),cmap='viridis',vmin=0,vmax=1,
                  edgecolors='#BFC7CB',linewidths=.35)
    ax.set_xticks(range(len(states)),states);ax.set_yticks(range(len(genes)),[label(ann.loc[g]) for g in genes],fontsize=9)
    ax.invert_yaxis();ax.set_xlabel('Provisional granulocyte state')
    ax.set_xlim(-.6,len(states)-.4);ax.set_title('Annotated state markers and immune reference genes',pad=15)
    cb=fig.colorbar(im,ax=ax,fraction=.04,pad=.04);cb.set_label('Mean log1p CP10K, scaled within gene')
    for f in [.2,.5,.8]:ax.scatter([],[],s=8+220*f,color='#87989F',edgecolors='#BFC7CB',label=f'{int(f*100)}% detected')
    ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(1.24,1.0),fontsize=9)
    fig.tight_layout();save(fig,'granulocyte_state_marker_dotplot')

    a.obs.to_csv(out/'granulocyte_state_cell_metadata.csv.gz')
    a.write_h5ad(out/'granulocyte_exploratory_states.h5ad',compression='gzip')
    summary={'cells':len(a),'days':{'2':int((day==2).sum()),'7':int((day==7).sum())},
             'states':len(states),'primary_resolution':RESOLUTION,'seed':SEED,
             'HVGs_after_mito_exclusion':int(a.var.highly_variable.sum()),
             'state_counts':a.obs.exploratory_state.value_counts().reindex(states).to_dict(),
             'selected_markers':selected[['state','gene_id','abbreviation','description','mean_CP10K_state','fraction_detected_state','state_vs_other_log2_ratio','positive_within_both_days']].to_dict('records'),
             'within_day_recurrent_selected_markers':int(selected.positive_within_both_days.sum()),
             'selected_markers_positive_in_at_least_four_depth_draws':int((marker_check.positive_direction_fraction>=.8).sum()),
             'total_selected_markers':len(selected),'clustering_sensitivity':checks,'day_and_depth_associations':association,
             'all_cells_qualify_at_1000_UMI':bool(eligible.all()),
             'minimum_original_host_UMIs':int(total.min()),
             'one_pool_per_day':True,'validated_states':False,'pvalues_computed':False,'trajectory_inferred':False,
             'inputs':{'data/processed/fatbody_counts.h5ad':sha(path),'data/gene_annotation.csv':sha(root/'data/gene_annotation.csv')},
             'limitation':'Operational expression clusters can reflect day/library and depth. Technical stability and same-data marker ranking do not validate cell identities.'}
    (prov/'revision_cell_states_summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:int(x) if isinstance(x,np.integer) else str(x)))
    checks_record={'status':'PASS','integer_counts_nonnegative':True,'all_original_cell_ids_preserved':a.n_obs==3683,
                   'same_shared_UMAP_coordinates_for_day_panels':True,'all_exact_depth_totals_1000':True,
                   'all_original_genes_retained':a.n_vars==19763,'no_inferential_columns':not any('pval' in c.lower() or 'fdr' in c.lower() for c in markers.columns),
                   'all_state_day_fractions_sum_to_one':bool(np.allclose(state_table.groupby('day').fraction_of_day_granulocytes.sum(),1)),
                   'all_markers_use_source_gene_ids':bool(selected.gene_id.isin(ann.index).all()),
                   'interpretation':'Internal accounting and technical checks only; no biological state validation.'}
    (prov/'revision_cell_states_checks.json').write_text(json.dumps(checks_record,indent=2))
    additional_state_checks(root,a)
    print(json.dumps({k:v for k,v in summary.items() if k not in ['selected_markers','inputs']},indent=2,default=str),flush=True)

if __name__=='__main__':main()
