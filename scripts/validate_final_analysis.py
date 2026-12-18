"""Independent checks of final candidate, granulocyte and external-context tables."""
from pathlib import Path
import ast
import hashlib
import json
import re
import anndata as ad
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'provenance';I=ROOT/'results/immune_candidates';E=ROOT/'results/external'
checks=[]
def check(name,condition):
    checks.append({'check':name,'passed':bool(condition)})
    assert condition,name
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for x in iter(lambda:f.read(2**20),b''):h.update(x)
    return h.hexdigest()

ranked=pd.read_csv(I/'immune_candidate_ranked.csv')
passing=pd.read_csv(I/'immune_candidates_passing.csv')
summary=json.loads((P/'immune_candidate_summary.json').read_text())
proto=json.loads((P/'immune_candidate_protocol.json').read_text())
gate=ranked.informative_annotation & ranked.eligible_gene & ranked.effect_gate & ranked.depth_gate_500 & ranked.depth_gate_1000
check('immune ranking IDs unique',ranked.gene_id.is_unique)
check('immune gate arithmetic',(gate==ranked.passes_exploratory_screen).all())
check('passing IDs match full ranking',passing.gene_id.tolist()==ranked.loc[gate,'gene_id'].tolist())
check('passing count matches summary',len(passing)==summary['passes_exploratory_screen'])
check('post-midterm protocol labelled', 'not preregistered' in proto['timing'])
check('no immune candidate significance columns',not any(re.search(r'(^p$|pval|p_val|padj|fdr)',x.lower()) for x in ranked.columns))
lrim=ranked.set_index('gene_id').loc['AAEL008658']
check('LRIM16 500-UMI detection failure retained',not lrim.passes_exploratory_screen and lrim.eligibility_fraction_500<0.8)
check('strict direction reversal result negative',summary['all_gene_robust_reversals_retained']==0)

a=ad.read_h5ad(ROOT/'data/processed/fatbody_counts.h5ad')
c=a.X.tocsr();total=np.asarray(c.sum(axis=1)).ravel()
panel=pd.read_csv(I/'granulocyte_selected_gene_summary.csv')
original=panel[panel.condition=='All retained cells']
for row in original.itertuples():
    sel=(a.obs.author_cell_type.eq('Hemocyte_Granulocyte') & a.obs.day.eq(row.day)).to_numpy()
    x=np.asarray(c[sel,a.var_names.get_loc(row.gene_id)].toarray()).ravel()
    check(f'granulocyte independent mean {row.gene_id} day{row.day}',np.isclose(np.mean(x/total[sel]*10000),row.mean_CP10K,rtol=1e-10))
    check(f'granulocyte independent detection {row.gene_id} day{row.day}',np.isclose(np.mean(x>0),row.fraction_detected,atol=1e-12))
coverage=pd.read_csv(I/'granulocyte_depth_coverage.csv')
for row in coverage.itertuples():
    sel=(a.obs.author_cell_type.eq('Hemocyte_Granulocyte') & a.obs.day.eq(row.day)).to_numpy()
    check(f'granulocyte depth qualification {row.target} day{row.day}',int((total[sel]>=row.target).sum())==row.n_qualified==row.n_all_granulocytes)
del a,c

external_manifest=json.loads((ROOT/'data/external/source_manifest.json').read_text())
for item in external_manifest['files']:
    check('external frozen source '+item['path'],sha(ROOT/item['path'])==item['sha256'])
timecourse=pd.read_csv(E/'candidate_timecourse_TPM.csv')
contrasts=pd.read_csv(E/'candidate_24_to_48h_contrasts.csv')
check('external endpoint 48h, no day7',timecourse.hours_post_bloodmeal.dropna().max()==48)
for row in contrasts.itertuples():
    values=timecourse[timecourse.gene_id.eq(row.gene_id)].set_index('hours_post_bloodmeal').published_TPM
    x,y=values.loc[24],values.loc[48]
    ratio=np.log2((y+1)/(x+1))
    check('external independent TPM contrast '+row.gene_id,np.isclose(ratio,row.log2_TPM_ratio_48_vs_24_plus1,atol=1e-12))
check('external contrasts explicitly contextual',contrasts.interpretation.str.contains('not D2-D7 validation',regex=False).all())
anatomy=pd.read_csv(E/'candidate_anterior_posterior_TPM.csv')
anatomy=anatomy[anatomy.gene_id.eq('AAEL004522')]
anatomy=anatomy.pivot(index='condition',columns='region',values='published_TPM')
ratios=pd.read_csv(E/'GAM1_anatomical_ratios.csv').set_index('condition')
check('external anatomy ratio arithmetic',np.allclose((anatomy['Anterior midgut']/anatomy['Posterior midgut']).loc[ratios.index],ratios.anterior_to_posterior_TPM_ratio))
for folder in [I,E,ROOT/'results/final_figures']:
    check('figure pairs '+folder.name,{p.stem for p in folder.glob('*.png')}=={p.stem for p in folder.glob('*.svg')})

nb=ROOT/'Final_Project_Walkthrough.ipynb'
if nb.exists():
    cells=json.loads(nb.read_text())['cells']
    code=[x for x in cells if x['cell_type']=='code']
    for x in code:ast.parse(''.join(x['source']))
    check('final notebook executed cells',all(isinstance(x.get('execution_count'),int) and x.get('outputs') for x in code))
    check('final notebook has no captured errors',not any(out.get('output_type')=='error' for x in code for out in x.get('outputs',[])))
record={'status':'PASS','checks':len(checks),'results':checks,
        'meaning':'Independent final table/count arithmetic, source hashes and notebook checks. No biological time-effect validation.'}
(P/'FINAL_ANALYSIS_VALIDATION.json').write_text(json.dumps(record,indent=2))
print('Final analysis validation PASS:',len(checks),'checks')
