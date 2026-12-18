"""Verify shipped count assets, portable code paths and independent design facts."""
from pathlib import Path
import ast
import hashlib
import importlib.metadata
import json
import re
import sys
import argparse
import anndata as ad
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--allow-reserialized-counts',action='store_true',help='Validate recovered count content instead of HDF5 container bytes')
args=parser.parse_args()
checks=[]
def check(name, condition, detail=''):
    item={'check':name,'passed':bool(condition),'detail':str(detail)}
    checks.append(item)
    assert condition, item
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

manifest=json.loads((ROOT/'provenance/portable_inputs.json').read_text())
for row in manifest:
    p=ROOT/row['path']
    if args.allow_reserialized_counts and p.name.endswith('_counts.h5ad'):
        continue
    check('included_input_hash:'+row['path'],p.exists() and sha(p)==row['sha256'])
for p in list((ROOT/'scripts').glob('*.py'))+[ROOT/'run_all.py']:
    tree=ast.parse(p.read_text())
    prefixes=('/Users/','/private/tmp/','/mnt/data/')
    # Bare prefixes can appear in assertions checking that generated output has
    # no local paths. They are not actual file-path dependencies.
    paths=[n.value for n in ast.walk(tree) if isinstance(n,ast.Constant) and isinstance(n.value,str)
           and n.value.startswith(prefixes) and n.value not in prefixes]
    check('portable_python:'+p.name,not paths)
check('no symbolic links in portable content',not any(p.is_symlink() for p in ROOT.rglob('*') if not any(x in p.parts for x in ['.cache','.build','node_modules'])))
fingerprints=json.loads((ROOT/'provenance/count_content_fingerprints.json').read_text())
for tissue, expected in [('midgut',{2:7512,7:6935}),('fatbody',{2:13400,7:14326})]:
    p=ROOT/'data/processed'/f'{tissue}_counts.h5ad'
    a=ad.read_h5ad(p)
    check(tissue+' gene count',a.n_vars==19763)
    check(tissue+' retained cell counts',a.obs.groupby('day',observed=True).size().to_dict()==expected)
    c=a.X.tocsr()
    c.sort_indices()
    h=hashlib.sha256()
    for array in [c.indptr,c.indices,c.data]:h.update(np.asarray(array,dtype='<i8').tobytes())
    h.update(('\n'.join(a.obs_names)+'\n').encode())
    h.update(('\n'.join(a.var_names)+'\n').encode())
    check(tissue+' frozen integer count content',h.hexdigest()==fingerprints[tissue]['sha256'])
    check(tissue+' input integer counts',np.all(c.data>=0) and np.equal(c.data,np.floor(c.data)).all())
    n=np.asarray(c.sum(axis=1)).ravel()
    g=np.diff(c.indptr)
    check(tissue+' atlas UMI totals',np.array_equal(n,a.obs.author_n_counts.to_numpy()))
    check(tissue+' atlas detected genes',np.array_equal(g,a.obs.author_n_genes.to_numpy()))
    check(tissue+' two pooled libraries',a.obs.sample_id.nunique()==2)
    check(tissue+' one library per day',a.obs.groupby('day',observed=True).sample_id.nunique().eq(1).all())
    b=ad.read_h5ad(ROOT/'data/processed'/f'{tissue}.h5ad')
    check(tissue+' normalized alignment',a.obs_names.equals(b.obs_names) and a.var_names.equals(b.var_names))
    check(tissue+' preserved raw layer',(b.layers['counts']!=c).nnz==0)
    normalized=b.X.copy();normalized.data=np.expm1(normalized.data)
    check(tissue+' normalization sums',np.allclose(np.asarray(normalized.sum(axis=1)).ravel(),10000,rtol=2e-6))
    del a,b,c

qc=pd.read_csv(ROOT/'results/tables/input_reconciliation.csv')
check('four pooled libraries total',len(qc)==4)
check('42173 retained cells total',int(qc.retained_cells.sum())==42173)
record={'status':'PASS','checks':len(checks),'results':checks,
        'python':sys.version,'biological_replication':False,
        'meaning':'File identity, packaged-count reconciliation and arithmetic checks; not biological validation',
        'libraries':{p:importlib.metadata.version(p) for p in ['anndata','numpy','pandas','scipy','scanpy','matplotlib','seaborn']}}
(ROOT/'provenance/PORTABLE_VALIDATION.json').write_text(json.dumps(record,indent=2))
print('Portable validation PASS:',len(checks),'checks')
