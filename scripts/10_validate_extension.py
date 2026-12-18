"""Independent arithmetic/scope checks for the additional exploratory analysis."""
from common import *
checks=[]
def check(name,ok):
    checks.append(dict(check=name,passed=bool(ok)))
    assert ok,name
proto=json.loads((TABLES/'extension_protocol.json').read_text())
check('primary scope fixed at 100 cells',proto['min_cells_original']==100)
check('two molecule targets and five fixed seeds',proto['depth_targets']==[500,1000] and len(set(proto['seeds']))==5)
check('no causal or inferential claim',not proto['pvalues'] and not proto['causal_attribution'])
identity=pd.read_csv(TABLES/'extension_identity_checks.csv')
check('26 original/restricted/rarefied accounting identities',len(identity)==26)
check('identity error tolerance',identity.max_identity_error.max()<1e-7)
draws=pd.read_csv(TABLES/'extension_exact_depth_draws.csv.gz')
check('complete technical draw grid',len(draws)==19763*2*2*5)
check('no duplicate gene-tissue-target-seed',not draws.duplicated(['tissue','target','seed','gene_id']).any())
for tissue in ['midgut','fatbody']:
    a=load(tissue);counts=a.layers['counts'];ct=a.obs.author_cell_type.astype(str).to_numpy();day=a.obs.day.to_numpy()
    tab=pd.crosstab(a.obs.author_cell_type,a.obs.day)
    names=sorted(tab.index[(tab[2]>=100)&(tab[7]>=100)].astype(str))
    b=pd.read_csv(TABLES/(tissue+'_composition_state_decomposition.csv.gz')).set_index('gene_id')
    check(tissue+' all genes retained',len(b)==19763 and b.index.is_unique)
    check(tissue+' exact decomposition',np.allclose(b.observed_delta,b.composition_component+b.within_type_component,atol=1e-8))
    check(tissue+' standardized delta is within component',np.allclose(b.standardized_mean_day7-b.standardized_mean_day2,b.within_type_component,atol=1e-8))
    check(tissue+' finite primary effects',np.isfinite(b[['observed_log2_ratio','standardized_log2_ratio']]).all().all())
    check(tissue+' absolute share bounded',b.composition_absolute_share.between(0,1).all())
    # Recompute selected genes directly from original sparse counts with different code.
    for gene in ['AAEL012340','AAEL002360','AAEL004522','AAEL000549','AAEL008658','AAEL023187']:
        j=a.var_names.get_loc(gene);profile=[];props=[]
        total=np.asarray(counts.sum(axis=1)).ravel()
        percell=np.asarray(counts[:,j].toarray()).ravel()/total*10000
        for t in [2,7]:
            celln=np.array([sum((ct==name)&(day==t)) for name in names]);props.append(celln/celln.sum())
            profile.append(np.array([percell[(ct==name)&(day==t)].mean() for name in names]))
        p,q=props;m,n=profile
        actual=q@n-p@m
        component=np.dot(q-p,(n+m)/2)
        within=np.dot((q+p)/2,n-m)
        check(tissue+' independent effect '+gene,np.isclose(actual,b.loc[gene,'observed_delta'],atol=1e-8))
        check(tissue+' independent composition '+gene,np.isclose(component,b.loc[gene,'composition_component'],atol=1e-8))
        check(tissue+' independent within '+gene,np.isclose(within,b.loc[gene,'within_type_component'],atol=1e-8))
    d=draws[draws.tissue==tissue]
    for target in [500,1000]:
        q=d[d.target==target]
        freq=q.assign(rev=q.category.eq('Direction reversal')).groupby('gene_id').rev.mean()
        check(tissue+f' reversal recurrence {target}',np.allclose(b.loc[freq.index,f'reversal_fraction_at_{target}'],freq))
    check(tissue+' strict reversal result remains negative',b.robust_direction_reversal.sum()==0)
    scope=pd.read_csv(TABLES/'extension_scope_sensitivity_all_genes.csv.gz')
    scope=scope[scope.tissue.eq(tissue)&scope.min_cells.eq(100)].set_index('gene_id')
    for col in ['observed_log2_ratio','standardized_log2_ratio','composition_component','within_type_component']:
        check(tissue+' scope consistency '+col,np.allclose(b.loc[scope.index,col],scope[col],atol=1e-8))
# Synthetic controls prove the identity can distinguish composition-only and within-only changes.
p=np.array([.8,.2]);q=np.array([.2,.8]);mu=np.array([10.,1.])
C=(q-p)@mu;W=np.dot((q+p)/2,mu-mu)
check('synthetic composition-only control',abs(W)<1e-12 and np.isclose(C,q@mu-p@mu))
q=p.copy();m=np.array([10.,1.]);n=np.array([5.,3.])
C=np.dot(q-p,(m+n)/2);W=np.dot((p+q)/2,n-m)
check('synthetic within-only control',abs(C)<1e-12 and np.isclose(W,q@n-p@m))
report=(ROOT/'REPORT.html').read_text()
check('report distinguishes reproduction and exploration','What reproduces the paper' in report)
check('negative reversal result disclosed','No gene meets the strict direction-reversal rule' in report)
check('not novel method or validated discovery','not a new statistical method' in report and 'not an exhaustive literature novelty claim' in report)
record=dict(status='PASS',checks=len(checks),results=checks,
    interpretation='Internal accounting and technical-sensitivity checks; not independent biological validation')
(ROOT/'EXTENSION_VALIDATION.json').write_text(json.dumps(record,indent=2))
print('Extension PASS:',len(checks),'checks')
