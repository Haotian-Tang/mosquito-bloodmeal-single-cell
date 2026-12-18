"""Recover author-retained cells from public unfiltered integer counts.

All author labels are reference labels, not new discoveries. All droplets outside
the recovered whitelist are excluded. Recomputed UMI/gene metrics are compared to
the public atlas before downstream analysis. No corrected expression is imported.
"""
from common import *
import gzip, re
from scipy import sparse
import anndata as ad
from atlas_decode import decode

def read_selected(path, barcode_pos, keep_genes, nrows):
    rr=[];cc=[];vv=[]; seen=0
    with gzip.open(path,'rt') as f:
        line=next(f)
        assert line.startswith('%%MatrixMarket matrix coordinate integer general'),line
        for line in f:
            if not line.startswith('%'):ng,nb,nnz=map(int,line.split());break
        assert len(barcode_pos)==nb+1
        gmap=np.full(ng+1,-1,dtype=np.int32)
        gmap[np.asarray(keep_genes)+1]=np.arange(len(keep_genes))
        for x in pd.read_csv(f,sep=r'\s+',header=None,names=['gene','barcode','count'],
                             dtype=np.int32,chunksize=1000000):
            assert (x['count']>=0).all()
            gi=gmap[x.gene.to_numpy()];bi=barcode_pos[x.barcode.to_numpy()]
            keep=(gi>=0)&(bi>=0)
            rr.append(bi[keep]);cc.append(gi[keep]);vv.append(x['count'].to_numpy()[keep]);seen+=len(x)
        assert seen==nnz,(seen,nnz)
    return sparse.coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),
                             shape=(nrows,len(keep_genes)),dtype=np.int32).tocsr()

audits=[];qcs=[];provenance=[]
for tissue in ['midgut','fatbody']:
    obs_path=SOURCE/(tissue+'_obs.bin');var_path=SOURCE/(tissue+'_var.bin')
    assert obs_path.exists() and var_path.exists(), 'Run scripts/download_data.py first'
    obs=decode(obs_path).set_index('name_0');var=decode(var_path).set_index('name_0')
    assert obs.index.is_unique and var.index.is_unique
    obs.rename(columns={'cell.type':'author_cell_type','sample':'timepoint','nbUMI':'author_n_counts',
                        'nbGenes':'author_n_genes','percent.mt':'author_pct_mt'},inplace=True)
    obs['day']=obs.timepoint.map({'2dpbm':2,'7dpbm':7}).astype(int)
    obs['tissue']=tissue
    obs.to_csv(ROOT/'data'/('author_'+tissue+'_cells.csv'))
    parts=[]
    for sid,(tis,day,code) in SAMPLES.items():
        if tis!=tissue:continue
        d=SOURCE/'raw_counts'/sid
        names=pd.read_csv(next(d.glob('*features*')),sep='\t',header=None)
        bars=pd.read_csv(next(d.glob('*barcodes*')),sep='\t',header=None)[0].astype(str)
        sub=obs[obs.day==day].copy();sub['sample_id']=sid;sub['library']=code
        lookup={str(v).removesuffix('-1'):i+1 for i,v in enumerate(bars)}
        target=[str(v).removeprefix(code+'_').removesuffix('-1') for v in sub.index]
        assert len(set(target))==len(target)
        assert all(x in lookup for x in target),'Author barcodes missing from GEO raw matrix'
        pos=np.full(len(bars)+1,-1,dtype=np.int32)
        pos[[lookup[x] for x in target]]=np.arange(len(sub))
        gi={v:i for i,v in enumerate(names[0])};keep=[gi[v] for v in var.index]
        print('Reading',sid, 'retained',len(sub),'of',len(bars),'droplets',flush=True)
        X=read_selected(next(d.glob('*matrix*')),pos,keep,len(sub))
        a=ad.AnnData(X=X,obs=sub,var=pd.DataFrame(index=var.index))
        a.obs['n_counts']=np.asarray(X.sum(axis=1)).ravel()
        a.obs['n_genes']=X.getnnz(axis=1)
        # Author scripts define MTgenes explicitly; do not use human "MT-" prefixes.
        text=(SOURCE/'author_code'/('midgut_integration.R')).read_text()
        mt=list(dict.fromkeys(re.findall(r'AAEL\d+',text.split('MTgenes <-c(')[1].split(')')[0])))
        a.var['mitochondrial']=a.var_names.isin(mt)
        a.obs['pct_mt']=np.asarray(X[:,a.var.mitochondrial.to_numpy()].sum(axis=1)).ravel()/a.obs.n_counts*100
        umidiff=np.max(np.abs(a.obs.n_counts-a.obs.author_n_counts))
        gdiff=np.max(np.abs(a.obs.n_genes-a.obs.author_n_genes))
        mtdiff=np.max(np.abs(a.obs.pct_mt-a.obs.author_pct_mt))
        audit=dict(sample_id=sid,tissue=tissue,day=day,n_droplets=len(bars),retained_cells=len(sub),
                   features=a.n_vars,raw_count_sum=int(X.sum()),max_author_UMI_difference=float(umidiff),
                   max_author_gene_difference=int(gdiff),max_author_pct_mt_difference=float(mtdiff))
        print(audit,flush=True)
        # Tolerate only floating point rounding, never mismatched counts/barcodes.
        assert umidiff<0.1 and gdiff==0 and mtdiff<0.01,audit
        audits.append(audit);qcs.append(a.obs.copy());parts.append(a)
        for x in sorted(d.glob('*')):
            provenance.append(dict(file=str(x.relative_to(ROOT)),bytes=x.stat().st_size,sha256=sha(x),
                url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8625nnn/{sid}/suppl/{x.name}'))
    a=ad.concat(parts,join='inner',merge='same');a.var_names.name='gene_id'
    a.write_h5ad(PROCESSED/(tissue+'_counts.h5ad'),compression='gzip')
    pd.crosstab(a.obs.author_cell_type,a.obs.timepoint).to_csv(TABLES/(tissue+'_author_cell_counts.csv'))
pd.DataFrame(audits).to_csv(TABLES/'input_reconciliation.csv',index=False)
pd.concat(qcs).to_csv(TABLES/'cell_metadata_and_qc.csv.gz')
pd.DataFrame(provenance).to_csv(ROOT/'provenance/download_manifest.csv',index=False)
dump('design_audit.json',dict(independent_libraries_per_tissue_timepoint=1,organs_pooled_per_library=7,
    timepoints=[2,7],time_batch_confounded=True,paired_individuals=False,
    inferential_DE_enabled=False,raw_FASTQ_reprocessed=False,author_labels_used=True,
    author_whitelist_recovered_from_public_atlas=True))
print('Preparation complete',flush=True)
