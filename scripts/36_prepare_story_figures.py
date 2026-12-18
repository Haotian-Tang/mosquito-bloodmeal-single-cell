"""Presentation-only views of frozen analysis results; no new biological tests.

Run with the scientific Python environment. Existing results are not overwritten.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/story_v3'
OUT.mkdir(parents=True, exist_ok=True)
tables = ROOT / 'results/tables'
base_path = tables / 'fatbody_composition_state_decomposition.csv.gz'
scope_path = tables / 'extension_scope_coverage.csv'
draw_path = tables / 'extension_exact_depth_draws.csv.gz'
base = pd.read_csv(base_path).set_index('gene_id')
scope = pd.read_csv(scope_path)
scope = scope[(scope.tissue == 'fatbody') & (scope.scope == 'type composition') & (scope.target == 0)]
gran = scope[scope.cell_type == 'Hemocyte_Granulocyte'].set_index('day')
totals = scope.groupby('day').included_cells.sum()
names = sorted(scope.cell_type.unique())
assert len(names) == 11
assert [int(totals[d]) for d in (2, 7)] == [13233, 13915]
assert [int(gran.loc[d, 'included_cells']) for d in (2, 7)] == [1129, 2554]

genes = [('AAEL019650', 'NimB2'), ('AAEL000200', 'VLG-1')]
draws = pd.read_csv(draw_path)
draws = draws[(draws.tissue == 'fatbody') & draws.gene_id.isin([g for g, _ in genes])]
rows = []
for gene, label in genes:
    r = base.loc[gene]
    assert abs(r.observed_delta - r.composition_component - r.within_type_component) < 1e-8
    dd = draws[draws.gene_id == gene]
    assert len(dd) == 10 and dd.eligible_gene.all()
    assert (dd.observed_log2_ratio > 0).all() and (dd.standardized_log2_ratio > 0).all()
    larger_mix = dd.composition_component > dd.within_type_component
    assert larger_mix.all() if label == 'NimB2' else (~larger_mix).all()
    rows.append(dict(gene_id=gene, label=label,
        observed_day2=float(r.observed_mean_day2), observed_day7=float(r.observed_mean_day7),
        fixed_day2=float(r.standardized_mean_day2), fixed_day7=float(r.standardized_mean_day7),
        observed_change=float(r.observed_delta), mixture=float(r.composition_component),
        within=float(r.within_type_component),
        depth=[dict(target=int(target), **{col: float(dd[dd.target == target][col].median()) for col in
          ['composition_component', 'within_type_component', 'observed_log2_ratio', 'standardized_log2_ratio']})
          for target in (500, 1000)]))

data = dict(scope='Eleven author reference types with at least 100 cells on each day',
    units='Linear mean per-cell host CP10K',
    formula='delta = sum((p7-p2)*(mu7+mu2)/2) + sum((p7+p2)*(mu7-mu2)/2)',
    day2=dict(cells=int(totals[2]), granulocytes=int(gran.loc[2, 'included_cells']),
              granulocyte_percent=float(gran.loc[2, 'proportion'] * 100)),
    day7=dict(cells=int(totals[7]), granulocytes=int(gran.loc[7, 'included_cells']),
              granulocyte_percent=float(gran.loc[7, 'proportion'] * 100)),
    genes=rows, biological_pvalues=False,
    caveats=['Captured composition, not absolute tissue cell numbers',
             'Relative expression, not absolute mRNA per cell',
             'Within-type term may include unmeasured substate mixtures and library differences',
             'One pooled library per tissue and day; no unfed control'],
    source_hashes={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
      for p in [base_path, scope_path, draw_path]})
(ROOT / 'provenance/story_v3_data.json').write_text(json.dumps(data, indent=2) + '\n')
pd.DataFrame(rows).drop(columns='depth').to_csv(OUT / 'two_gene_decomposition.csv', index=False)

# Reuse the previously computed, unintegrated UMAP coordinates. No reclustering.
a = ad.read_h5ad(ROOT / 'data/processed/fatbody.h5ad', backed='r')
keep = a.obs.author_cell_type.astype(str).isin(names).to_numpy()
xy = np.asarray(a.obsm['X_umap'])[keep]
is_gran = a.obs.author_cell_type.astype(str).to_numpy()[keep] == 'Hemocyte_Granulocyte'
assert len(xy) == int(totals.sum()) and is_gran.sum() == 3683
plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none', 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(6.0, 4.15))
ax.scatter(xy[~is_gran, 0], xy[~is_gran, 1], s=2, c='#C9D3DA', alpha=.65, linewidths=0, rasterized=True)
ax.scatter(xy[is_gran, 0], xy[is_gran, 1], s=3, c='#DC813A', alpha=.8, linewidths=0, rasterized=True)
ax.set_xlabel('UMAP 1', fontsize=13, color='#164678')
ax.set_ylabel('UMAP 2', fontsize=13, color='#164678')
ax.set_xticks([]); ax.set_yticks([])
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['bottom', 'left']].set_color('#8496A4')
ax.margins(.06)
fig.tight_layout(pad=.8)
fig.savefig(OUT / 'fatbody_granulocytes_umap.png', dpi=240, facecolor='white')
fig.savefig(OUT / 'fatbody_granulocytes_umap.svg', facecolor='white')
plt.close(fig)

# Q&A figure: observed and fixed-mixture effects across molecule-matching checks.
fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.8), sharey=True)
for ax, row in zip(axes, rows):
    r = base.loc[row['gene_id']]
    obs = [r.observed_log2_ratio] + [q['observed_log2_ratio'] for q in row['depth']]
    fixed = [r.standardized_log2_ratio] + [q['standardized_log2_ratio'] for q in row['depth']]
    ax.plot(range(3), obs, 'o-', c='#DC813A', lw=2, ms=7, label='Observed mix')
    ax.plot(range(3), fixed, 'o-', c='#187F89', lw=2, ms=7, label='Fixed mix')
    ax.set_xticks(range(3), ['Original', '500 UMIs', '1,000 UMIs'], fontsize=12)
    ax.set_title(row['label'], fontsize=17, color='#164678')
    ax.set_ylim(0, 1.6); ax.set_yticks([0, .5, 1, 1.5])
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.2); ax.tick_params(axis='y', labelsize=12)
axes[0].set_ylabel('Relative-expression contrast\nlog2[(day 7 + 1)/(day 2 + 1)]', fontsize=12)
axes[1].legend(frameon=False, fontsize=12, loc='lower right')
fig.tight_layout()
fig.savefig(OUT / 'two_gene_depth_check.png', dpi=230, facecolor='white')
plt.close(fig)
print(json.dumps(data, indent=2))
