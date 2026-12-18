"""Read frozen midgut estimates for a digestive comparator in the presentation."""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/evidence_v6'
OUT.mkdir(parents=True,exist_ok=True)
prior=ROOT/'results/tables/midgut_prior_gene_decomposition.csv'
base=pd.read_csv(prior).set_index('gene_id')
source=ROOT/'results/tables/extension_cell_type_contributions.csv.gz'
contrib=pd.read_csv(source)
scope=pd.read_csv(ROOT/'results/tables/extension_scope_coverage.csv')
draws=pd.read_csv(ROOT/'results/tables/extension_exact_depth_draws.csv.gz')
r=base.loc['AAEL012340']
q=contrib[(contrib.tissue=='midgut')&(contrib.gene_id=='AAEL012340')].copy()
assert len(q)==6
q['midpoint_proportion']=(q.proportion_day2+q.proportion_day7)/2
for actual,expected in [((q.proportion_day2*q.mean_day2).sum(),r.observed_mean_day2),
 ((q.proportion_day7*q.mean_day7).sum(),r.observed_mean_day7),
 ((q.midpoint_proportion*q.mean_day2).sum(),r.standardized_mean_day2),
 ((q.midpoint_proportion*q.mean_day7).sum(),r.standardized_mean_day7),
 (q.composition_contribution.sum(),r.composition_component),
 (q.within_type_contribution.sum(),r.within_type_component)]:
 assert abs(actual-expected)<1e-8
dd=draws[(draws.tissue=='midgut')&(draws.gene_id=='AAEL012340')]
assert len(dd)==10 and dd.eligible_gene.all()
assert (dd.observed_log2_ratio<0).all() and (dd.standardized_log2_ratio<0).all()
assert (dd.within_type_component<0).all()
assert (dd.within_type_component.abs()>dd.composition_component.abs()).all()
coverage=scope[(scope.tissue=='midgut')&scope.scope.isin(['original common compartment','depth-qualified common compartment'])]
original=coverage[coverage.target==0].set_index('day')
assert int(original.loc[2,'included_cells'])==6876 and int(original.loc[7,'included_cells'])==6497
data=dict(gene_id='AAEL012340',label='Lipase 1',function='Lipid breakdown',tissue='Midgut',
 observed_day2=float(r.observed_mean_day2),observed_day7=float(r.observed_mean_day7),
 fixed_day2=float(r.standardized_mean_day2),fixed_day7=float(r.standardized_mean_day7),
 observed_change=float(r.observed_delta),mixture=float(r.composition_component),within=float(r.within_type_component),
 units='Linear mean per-cell host CP10K',common_types=6,day2_cells=6876,day7_cells=6497,
 reference_types=q.cell_type.tolist(),
 depth_draws=10,within_decline_preserved_in_all_depth_draws=True,
 depth_caveat='Midgut molecule-depth qualification changes the day-2 cell subset. The small mixture term changes sign at 1000 UMIs; do not claim identical component values.',
 coverage=coverage[['scope','target','day','included_cells']].to_dict('records'),
 functions=dict(NimB2='Mosquito hemocyte marker',VLG1='Vago-like gene linked to stress and virus interactions',Lipase1='Enzyme involved in lipid breakdown'),
 functional_sources=['https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/','https://pmc.ncbi.nlm.nih.gov/articles/PMC12302559/'],
 limitations=['Relative RNA, not enzyme activity','Descriptive contrast between two pooled libraries','VLG-1 is not an established antiviral activator'],
 source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [prior,source]})
(ROOT/'provenance/digestion_v6_data.json').write_text(json.dumps(data,indent=2)+'\n')
q.to_csv(OUT/'lipase1_six_type_accounting.csv',index=False)
dd.to_csv(OUT/'lipase1_exact_depth_draws.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(8,4.5))
x=np.arange(2)
a=[data['observed_day2'],data['fixed_day2']]
b=[data['observed_day7'],data['fixed_day7']]
ax.bar(x-.18,a,.32,color='#8C9CA9',label='Day 2')
ax.bar(x+.18,b,.32,color='#164678',label='Day 7')
for xx,v in zip(x-.18,a):ax.text(xx,v+.22,f'{v:.2f}',ha='center',fontsize=13)
for xx,v in zip(x+.18,b):ax.text(xx,v+.22,f'{v:.3f}',ha='center',fontsize=13)
ax.set_xticks(x,['Actual mix','Same mix'],fontsize=14)
ax.set_ylim(0,14);ax.set_ylabel('Mean relative RNA (CP10K)',fontsize=13)
ax.set_title('Midgut Lipase 1: a digestive comparator',fontsize=17,color='#164678')
ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,fontsize=12)
fig.tight_layout()
fig.savefig(OUT/'midgut_lipase1_same_mix.png',dpi=240,bbox_inches='tight',facecolor='white')
fig.savefig(OUT/'midgut_lipase1_same_mix.svg',bbox_inches='tight',facecolor='white')
plt.close(fig)
print(json.dumps({k:data[k] for k in ['label','observed_day2','observed_day7','fixed_day2','fixed_day7','mixture','within','common_types']}))
