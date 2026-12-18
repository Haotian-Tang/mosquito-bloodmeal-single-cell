"""Make presentation views and an audit table from frozen expression accounting.

No tests of biological significance and no changes to the analysis estimates.
"""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/evidence_v5'
OUT.mkdir(parents=True, exist_ok=True)
source = ROOT / 'results/tables/extension_cell_type_contributions.csv.gz'
allrows = pd.read_csv(source)
story = json.loads((ROOT / 'provenance/story_v3_data.json').read_text())
selected = [('Hemocyte_Granulocyte', 'Granulocytes', 'Immune cells'),
            ('Trophocyte_1', 'Trophocyte 1', 'Nutrient handling'),
            ('Trophocyte_2', 'Trophocyte 2', 'Nutrient handling')]
genes = []
audit = []
for s in story['genes']:
    q = allrows[(allrows.tissue == 'fatbody') & (allrows.gene_id == s['gene_id'])].copy()
    assert len(q) == 11
    q['midpoint_proportion'] = (q.proportion_day2 + q.proportion_day7) / 2
    q['observed_part_day2'] = q.proportion_day2 * q.mean_day2
    q['observed_part_day7'] = q.proportion_day7 * q.mean_day7
    q['fixed_part_day2'] = q.midpoint_proportion * q.mean_day2
    q['fixed_part_day7'] = q.midpoint_proportion * q.mean_day7
    q['recomputed_mixture'] = (q.proportion_day7-q.proportion_day2)*(q.mean_day2+q.mean_day7)/2
    q['recomputed_within'] = q.midpoint_proportion*(q.mean_day7-q.mean_day2)
    for col, expected in [('observed_part_day2',s['observed_day2']),
      ('observed_part_day7',s['observed_day7']),('fixed_part_day2',s['fixed_day2']),
      ('fixed_part_day7',s['fixed_day7']),('recomputed_mixture',s['mixture']),('recomputed_within',s['within'])]:
        assert abs(q[col].sum()-expected) < 1e-8, (s['label'], col)
    assert abs(q.midpoint_proportion.sum()-1) < 1e-10
    ix = q.set_index('cell_type')
    profiles = [dict(cell_type=ct,label=label,role=role,
                     mean_day2=float(ix.loc[ct,'mean_day2']),mean_day7=float(ix.loc[ct,'mean_day7']),
                     proportion_day2=float(ix.loc[ct,'proportion_day2']),
                     proportion_day7=float(ix.loc[ct,'proportion_day7'])) for ct,label,role in selected]
    genes.append({**s, 'profiles':profiles,
        'day2_reference_within_change':float((q.proportion_day2*(q.mean_day7-q.mean_day2)).sum()),
        'day7_reference_within_change':float((q.proportion_day7*(q.mean_day7-q.mean_day2)).sum())})
    q['gene_label']=s['label'];audit.append(q)
pd.concat(audit,ignore_index=True).to_csv(OUT/'all_11_type_accounting.csv',index=False)
data={'units':'Linear mean per-cell host CP10K','scope':'11 common author reference types',
      'displayed_type_count':3,'displayed_types':[{'cell_type':ct,'label':label,'role':role} for ct,label,role in selected],
      'selection_reason':'Granulocytes are the highlighted immune type; trophocytes 1 and 2 are abundant nutrient-associated reference types. All eleven types remain in accounting.',
      'midpoint_granulocyte_proportion':sum([story['day2']['granulocyte_percent'],story['day7']['granulocyte_percent']])/200,
      'fixed_weights':'For EACH reference type, midpoint of day-2 and day-7 captured proportions. Not equal weights across types.',
      'genes':genes,'biological_pvalues':False,
      'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest()}
(ROOT/'provenance/evidence_v5_data.json').write_text(json.dumps(data,indent=2)+'\n')

plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
orange,teal,navy,gray='#DC813A','#187F89','#164678','#8C9CA9'

# Scientific standalone version of the same-mix comparison used in the deck.
fig,axs=plt.subplots(1,2,figsize=(11.2,4.7),sharey=True)
for ax,g in zip(axs,genes):
    obs=[g['observed_day2'],g['observed_day7']]
    fixed=[g['fixed_day2'],g['fixed_day7']]
    ax.plot([2,7],obs,'o-',c=orange,lw=2.5,ms=8,label='Actual mix')
    ax.plot([2,7],fixed,'s--',c=teal,lw=2.5,ms=7,label='Same mix on both days')
    for x,y,off,c in [(2,obs[0],-23,orange),(7,obs[1],11,orange),
                       (2,fixed[0],11,teal),(7,fixed[1],-23,teal)]:
        ax.annotate(f'{y:.2f}',(x,y),xytext=(0,off),textcoords='offset points',
                    ha='center',fontsize=13,color=c,weight='bold')
    ax.set_title(g['label'],fontsize=18,color=navy)
    ax.set_xticks([2,7],['Day 2','Day 7'],fontsize=13)
    ax.set_xlim(.8,8.2);ax.set_ylim(0,8.5);ax.set_yticks([0,2,4,6,8])
    ax.tick_params(axis='y',labelsize=12);ax.grid(axis='y',alpha=.18)
    ax.spines[['top','right']].set_visible(False)
    ax.text(.5,-.21,f"Actual increase +{g['observed_change']:.2f}   Same-mix increase +{g['within']:.2f}",
            transform=ax.transAxes,ha='center',fontsize=12,color=navy)
axs[0].set_ylabel('Mean relative RNA (CP10K)',fontsize=13,color=navy)
handles,labels=axs[0].get_legend_handles_labels()
fig.legend(handles,labels,ncol=2,loc='lower center',bbox_to_anchor=(.5,-.01),fontsize=12,frameon=False)
fig.tight_layout(rect=(0,.12,1,1))
fig.savefig(OUT/'actual_vs_same_mix.png',dpi=240,bbox_inches='tight',facecolor='white')
fig.savefig(OUT/'actual_vs_same_mix.svg',bbox_inches='tight',facecolor='white')
plt.close(fig)

# Actual expression means within the three displayed reference types.
fig,axs=plt.subplots(1,2,figsize=(11.2,4.7))
for ax,g in zip(axs,genes):
    yy=np.arange(3)
    a=np.array([q['mean_day2'] for q in g['profiles']])
    b=np.array([q['mean_day7'] for q in g['profiles']])
    ax.barh(yy-.18,a,.32,color=gray,label='Day 2')
    ax.barh(yy+.18,b,.32,color=navy,label='Day 7')
    for y,v in zip(yy-.18,a):ax.text(v+.015*max(b),y,f'{v:.2f}',va='center',fontsize=11,color=navy)
    for y,v in zip(yy+.18,b):ax.text(v+.015*max(b),y,f'{v:.2f}',va='center',fontsize=11,color=navy)
    ax.set_yticks(yy,[q['label'] for q in g['profiles']],fontsize=12);ax.invert_yaxis()
    ax.set_xlim(0,max(b)*1.23);ax.set_title(g['label'],fontsize=18,color=navy)
    ax.set_xlabel('Mean relative RNA within type (CP10K)',fontsize=12,color=navy)
    ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
handles,labels=axs[0].get_legend_handles_labels()
fig.legend(handles,labels,ncol=2,loc='lower center',fontsize=12,frameon=False)
fig.tight_layout(rect=(0,.08,1,1))
fig.savefig(OUT/'within_type_expression.png',dpi=240,bbox_inches='tight',facecolor='white')
fig.savefig(OUT/'within_type_expression.svg',bbox_inches='tight',facecolor='white')
plt.close(fig)

# Full audit context outside the short main talk: all eleven types are retained.
q=pd.concat(audit,ignore_index=True)
order=q.cell_type.drop_duplicates().tolist()
labels=[s.replace('Hemocyte_Granulocyte','Granulocytes').replace('Fat_body_Yolk_cell','Yolk cell').replace('_',' ') for s in order]
fig,axs=plt.subplots(1,3,figsize=(15.5,6.5),sharey=True)
fractions=q[q.gene_label=='NimB2'].set_index('cell_type').loc[order]
series=[(fractions.proportion_day2*100,fractions.proportion_day7*100,'Captured cells (%)')]
for g in genes:
    gg=q[q.gene_label==g['label']].set_index('cell_type').loc[order]
    series.append((gg.mean_day2,gg.mean_day7,g['label']+' mean CP10K'))
yy=np.arange(len(order))
for ax,(a,b,title) in zip(axs,series):
    ax.hlines(yy,np.minimum(a,b),np.maximum(a,b),color='#BECBD3',lw=2)
    ax.scatter(a,yy,c=gray,s=45,label='Day 2',zorder=3)
    ax.scatter(b,yy,c=navy,s=45,label='Day 7',zorder=3)
    ax.set_title(title,fontsize=16,color=navy);ax.grid(axis='x',alpha=.15)
    ax.spines[['top','right']].set_visible(False);ax.set_ylim(len(order)-.5,-.5)
axs[0].set_yticks(yy,labels,fontsize=12)
axs[2].legend(frameon=False,loc='lower right',fontsize=12)
fig.tight_layout()
fig.savefig(OUT/'all_11_type_context.png',dpi=230,bbox_inches='tight',facecolor='white')
plt.close(fig)
print(json.dumps({'prepared_genes':[g['label'] for g in genes],
                  'displayed_types':len(selected),'accounted_types':11,
                  'NimB2_within':genes[0]['within'],'NimB2_mixture':genes[0]['mixture']}))
