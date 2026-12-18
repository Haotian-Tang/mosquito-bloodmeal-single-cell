"""Scientific/data integrity checks, independent arithmetic and artifact checks."""
from common import *
import re,ast,argparse
parser=argparse.ArgumentParser()
parser.add_argument('--require-raw',action='store_true',help='Require the optional downloaded unfiltered input matrices')
args=parser.parse_args()
omitted=[]
checks=[]
def check(name,ok,detail=''):
    checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
    if not ok:raise AssertionError((name,detail))
for row in json.loads((ROOT/'provenance/input_sources.json').read_text()):
    if row.get('members'):
        for n,h in row['members'].items():check('frozen_supplement:'+n,sha(ROOT/n)==h)
    else:
        path=ROOT/row['path']
        if not path.exists() and row['path'].startswith('data/source_audit/raw_counts/') and not args.require_raw:
            omitted.append(dict(path=row['path'],reason='Optional unfiltered source input not distributed; use --download for recovery and --require-raw to validate it'))
        else:check('frozen_source:'+row['path'],sha(path)==row['sha256'])
for path in list((ROOT/'scripts').glob('*.py'))+[ROOT/'run_all.py']:
    ast.parse(path.read_text());check('python_syntax:'+path.name,True)
audit=pd.read_csv(TABLES/'input_reconciliation.csv')
check('four independent pooled libraries',len(audit)==4)
check('author retained total',audit.retained_cells.sum()==42173)
check('exact author UMI and gene reconciliation',
      (audit.max_author_UMI_difference==0).all() and (audit.max_author_gene_difference==0).all())
check('MT reconciliation',audit.max_author_pct_mt_difference.max()<.01)
gene_sets=json.loads((ROOT/'data/gene_sets.json').read_text())
check('published sets have unique members',all(len(v)==len(set(v)) for v in gene_sets.values()))
check('134 gene sets',len(gene_sets)==134)
elig=pd.read_csv(TABLES/'contrast_eligibility.csv')
check('no contrast without minimum cells',
      (elig.eligible==((elig.day2_cells>=30)&(elig.day7_cells>=30))).all())
check('23 eligible reference type contrasts',elig.eligible.sum()==23)
for tissue,n in [('midgut',14447),('fatbody',27726)]:
    a=load(tissue);c=a.layers['counts'].tocsr()
    check(tissue+': shape',a.shape==(n,19763))
    check(tissue+': unique cells/genes',a.obs_names.is_unique and a.var_names.is_unique)
    check(tissue+': raw nonnegative integer counts',(c.data>=0).all() and np.equal(c.data,np.floor(c.data)).all())
    check(tissue+': per-cell counts',np.array_equal(np.asarray(c.sum(axis=1)).ravel(),a.obs.n_counts))
    check(tissue+': log normalized values',np.isfinite(a.X.data).all() and (a.X.data>=0).all())
    d=pd.read_csv(TABLES/(tissue+'_all_temporal_effects.csv.gz'))
    check(tissue+': no inferential DE columns',not any(re.search(r'(^p$|pval|p_val|padj|fdr)',s.lower()) for s in d.columns))
    check(tissue+': finite primary effects',np.isfinite(d.log2_CPM_ratio_7_vs_2).all())
    check(tissue+': no duplicate gene-type pairs',not d.duplicated(['cell_type','gene_id']).any())
    check(tissue+': candidate definition',np.array_equal(d.candidate_effect,d.eligible_gene&(d.log2_CPM_ratio_7_vs_2.abs()>=1)))
    rng=np.random.default_rng(123)
    # Independently recalculate one gene from every eligible type.
    for cell_type,group in d.groupby('cell_type'):
        r=group[group.eligible_gene].iloc[0];ix=a.var_names.get_loc(r.gene_id)
        i2=(a.obs.author_cell_type.eq(cell_type)&a.obs.day.eq(2)).to_numpy()
        i7=(a.obs.author_cell_type.eq(cell_type)&a.obs.day.eq(7)).to_numpy()
        s2=np.asarray(c[i2].sum(axis=0)).ravel();s7=np.asarray(c[i7].sum(axis=0)).ravel()
        _,_,e=effect(s2,s7)
        check(tissue+': independent effect '+cell_type,np.isclose(r.log2_CPM_ratio_7_vs_2,e[ix]))
        x2=np.mean(np.asarray(a.X[i2,ix].toarray()).ravel())
        # Stored mean CP10K is a mean after expm1, never expm1 of a mean log.
        mean2=np.expm1(a.X[i2,ix].toarray()).mean()
        check(tissue+': independent CP10K '+cell_type,np.isclose(r.mean_CP10K_day2,mean2,rtol=2e-6))
    score=pd.read_csv(PROCESSED/(tissue+'_cell_program_scores.csv.gz'),index_col=0)
    s=pd.read_csv(TABLES/'temporal_program_scores.csv')
    row=s[s.tissue==tissue].iloc[0]
    check(tissue+': program cell alignment',score.index.equals(a.obs.index))
    i2=a.obs.author_cell_type.eq(row.cell_type)&a.obs.day.eq(2)
    i7=a.obs.author_cell_type.eq(row.cell_type)&a.obs.day.eq(7)
    delta=score.loc[i7.to_numpy(),row.program].mean()-score.loc[i2.to_numpy(),row.program].mean()
    check(tissue+': program delta arithmetic',np.isclose(delta,row.delta_7_minus_2,atol=1e-7))
    check(tissue+': UMAP finite',np.isfinite(a.obsm['X_umap']).all())
protocol=json.loads((TABLES/'temporal_protocol.json').read_text())
check('population time-effect inference disabled',not protocol['p_values_computed'] and not protocol['FDR_computed'])
html=(ROOT/'REPORT.html').read_text()
check('standalone embedded report figures',html.count('data:image/png;base64,')>=15)
check('report no external script dependency','<script src=' not in html)
check('report preserves design limits','one pooled library per' in html.lower())
check('gene explorer populated','const data=[' in html and 'function plot()' in html)
check('SVG and PNG figure pairs',len(list(FIGURES.glob('*.png')))==len(list(FIGURES.glob('*.svg'))))
for p in FIGURES.glob('*.png'):check('PNG signature:'+p.name,p.read_bytes().startswith(b'\x89PNG\r\n\x1a\n'))
record=dict(status='PASS',checks=len(checks),results=checks,biological_replication=False,
    internal_arithmetic_and_provenance_validation=True,external_biological_validation=False,
    optional_raw_sources_omitted=omitted,all_original_raw_inputs_verified_in_this_run=not omitted)
(ROOT/'VALIDATION.json').write_text(json.dumps(record,indent=2))
print('PASS',len(checks),'integrity checks; this does not validate biological generalization.')
