"""Independent arithmetic checks of frozen report inputs; no count fitting.

This standard-library check does not download counts or claim to independently
revalidate the count-to-cell-type-mean calculation. See docs/REPRODUCIBILITY.md.
"""
from pathlib import Path
from collections import Counter
import ast,csv,gzip,hashlib,json,math

ROOT=Path(__file__).resolve().parents[1]
checks=[]
def check(name,condition):
 checks.append({'check':name,'passed':bool(condition)})
 assert condition,name
def close(x,y):return math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-8)
def rows(relative):
 path=ROOT/relative
 with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:return list(csv.DictReader(f))
def load(relative):return json.loads((ROOT/relative).read_text())
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()

evidence=load('provenance/evidence_v5_data.json')
digestion=load('provenance/digestion_v6_data.json')
fat=rows('results/evidence_v5/all_11_type_accounting.csv')
gut=rows('results/evidence_v6/lipase1_six_type_accounting.csv')
scope=rows('results/tables/extension_scope_coverage.csv')
original={}
for tissue,K,N2,N7 in [('fatbody',11,13233,13915),('midgut',6,6876,6497)]:
 counts={(q['cell_type'],int(q['day'])):int(q['included_cells']) for q in scope if q['tissue']==tissue and q['scope']=='type composition'}
 types={k for k,d in counts}
 check(tissue+' common type count',len(types)==K)
 for day,N in [(2,N2),(7,N7)]:
  check(tissue+' common denominator day'+str(day),sum(v for (k,d),v in counts.items() if d==day)==N)
  check(tissue+' >=100 original cells per type day'+str(day),all(counts[(k,day)]>=100 for k in types))
 original[tissue]=(counts,{2:N2,7:N7})
for result,source,tissue,K in [(g,[q for q in fat if q['gene_id']==g['gene_id']],'fatbody',11) for g in evidence['genes']]+[(digestion,gut,'midgut',6)]:
 gene=result['gene_id'];check(gene+' expected source rows',len(source)==K)
 actual=[];fixed=[]
 counts,N=original[tissue]
 for day in [2,7]:
  proportions=[float(q[f'proportion_day{day}']) for q in source]
  means=[float(q[f'mean_day{day}']) for q in source]
  weights=[(float(q['proportion_day2'])+float(q['proportion_day7']))/2 for q in source]
  check(gene+' proportions sum day'+str(day),close(sum(proportions),1))
  check(gene+' midpoint weights sum',close(sum(weights),1))
  for q,prop in zip(source,proportions):check(gene+' observed fraction '+q['cell_type']+' day'+str(day),close(prop,counts[(q['cell_type'],day)]/N[day]))
  actual.append(sum(p*m for p,m in zip(proportions,means)))
  fixed.append(sum(p*m for p,m in zip(weights,means)))
  check(gene+' actual mean day'+str(day),close(actual[-1],result[f'observed_day{day}']))
  check(gene+' standardized mean day'+str(day),close(fixed[-1],result[f'fixed_day{day}']))
 C=sum((float(q['proportion_day7'])-float(q['proportion_day2']))*(float(q['mean_day7'])+float(q['mean_day2']))/2 for q in source)
 W=sum((float(q['proportion_day7'])+float(q['proportion_day2']))*(float(q['mean_day7'])-float(q['mean_day2']))/2 for q in source)
 check(gene+' composition arithmetic',close(C,result['mixture']))
 check(gene+' within-type arithmetic',close(W,result['within']))
 check(gene+' W equals same-mix difference',close(W,fixed[1]-fixed[0]))
 check(gene+' exact linear identity',close(C+W,actual[1]-actual[0]))
 check(gene+' stored per-type terms',close(sum(float(q['composition_contribution']) for q in source),C) and close(sum(float(q['within_type_contribution']) for q in source),W))

draws=rows('results/reported/depth_draws_selected_genes.csv')
check('30 original selected molecular-draw records',len(draws)==30)
for gene in ['AAEL019650','AAEL000200','AAEL012340']:
 d=[q for q in draws if q['gene_id']==gene]
 check(gene+' five seeds at both depths',{(int(q['target']),int(q['seed'])) for q in d}=={(t,s) for t in [500,1000] for s in [17,29,43,71,101]})
 check(gene+' all stored draw gates pass',all(q['eligible_gene']=='True' for q in d))
 for q in d:
  C=float(q['composition_component']);W=float(q['within_type_component']);delta=float(q['observed_delta'])
  check(gene+' draw identity '+q['target']+'/'+q['seed'],close(C+W,delta))
 check(gene+' reported technical direction/component distinction',all(
   (float(q['composition_component'])>float(q['within_type_component'])>0 if gene=='AAEL019650' else
    float(q['within_type_component'])>float(q['composition_component'])>0 if gene=='AAEL000200' else
    float(q['within_type_component'])<0 and abs(float(q['within_type_component']))>abs(float(q['composition_component']))) for q in d))
for tissue,target,day,N in [('fatbody',500,2,13233),('fatbody',500,7,13915),('fatbody',1000,2,13233),('fatbody',1000,7,13915),('midgut',500,2,6699),('midgut',500,7,6497),('midgut',1000,2,1664),('midgut',1000,7,6497)]:
 q=next(q for q in scope if q['tissue']==tissue and q['scope']=='depth-qualified common compartment' and int(q['target'])==target and int(q['day'])==day)
 check('qualification '+tissue+'/'+str(target)+'/'+str(day),int(q['included_cells'])==N)

cells=rows('results/evidence_v7/fatbody_all_cells_umap.csv.gz')
check('27726 unique plotted cells',len(cells)==len({q['cell_barcode'] for q in cells})==27726)
check('16 source labels and nine display groups',len({q['author_cell_type'] for q in cells})==16 and len({q['display_group'] for q in cells})==9)
check('actual day counts',Counter(int(q['day']) for q in cells)==Counter({2:13400,7:14326}))
check('finite saved coordinates',all(math.isfinite(float(q[k])) for q in cells for k in ['UMAP1','UMAP2']))
audit=load('provenance/atlas_v8_label_audit.json');cut=audit['region_orientation']['cut_UMAP1']
check('predominant regions retain one Day2 exception',Counter(('left' if float(q['UMAP1'])<cut else 'right',int(q['day'])) for q in cells)==Counter({('left',7):14326,('left',2):1,('right',2):13399}))
for q in load('results/report_v9/manifest.json')['source_files']:
 check('frozen figure input '+q['path'],sha(ROOT/q['path'])==q['sha256'])
for path in list((ROOT/'scripts').glob('*.py'))+[ROOT/'run_all.py',ROOT/'reproduce.py']:
 ast.parse(path.read_text());check('Python syntax '+path.name,True)
record={'status':'PASS','checks':len(checks),'results':checks,
 'scope':'Frozen downstream numeric/input identity checks, not raw-count recovery or biological validation.',
 'raw_count_layer_rechecked_in_this_run':False,'network_download_tested_in_this_run':False}
(ROOT/'provenance/release_validation.json').write_text(json.dumps(record,indent=2)+'\n')
print('PASS:',len(checks),'reported-result and code checks; no new biological inference.')
