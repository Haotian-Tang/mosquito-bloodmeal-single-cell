#!/usr/bin/env python3
"""Display every retained fat-body cell on the saved embedding; no reclustering.

Nine display groups summarize the 16 source annotations. The original labels
are retained in all data exports. This is visual grouping, not reannotation.
"""
from pathlib import Path
import hashlib
import json

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/evidence_v7'
PROV = ROOT / 'provenance/atlas_v7_data.json'

GROUPS = {
    **{f'Trophocyte_{i}': 'Trophocytes' for i in range(1, 5)},
    **{f'Fat_body_Yolk_cell_{i}': 'Yolk cells' for i in range(1, 5)},
    'Hemocyte_Granulocyte': 'Granulocytes',
    'Hemocyte_Oenocytoid': 'Oenocytoids',
    'Oenocyte': 'Oenocytes',
    'Oenocyte_like': 'Oenocytes',
    'Epidermal_cell': 'Epidermal cells',
    'Muscle_cell': 'Muscle cells',
    'Neuroendocrine_cell': 'Neuroendocrine cells',
    'Tracheoblast': 'Tracheoblasts',
}
COLORS = {
    'Trophocytes': '#4C78A8',
    'Yolk cells': '#9B9F17',
    'Granulocytes': '#E17C34',
    'Oenocytoids': '#D62728',
    'Oenocytes': '#B279A2',
    'Epidermal cells': '#7A7A7A',
    'Muscle cells': '#56B4E9',
    'Neuroendocrine cells': '#8C564B',
    'Tracheoblasts': '#009E73',
}


def render(xy, labels, order, colors, stem, companion=False):
    # At 780 x 430 slide placement, the main figure's legend is ~14 px.
    figsize = (12.0, 7.1) if companion else (9.75, 5.375)
    font = 12.5 if companion else 13.0
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': font,
                         'svg.fonttype': 'none', 'axes.labelsize': font + 1})
    fig = plt.figure(figsize=figsize, facecolor='white')
    ax = fig.add_axes([.055, .275 if companion else .255, .93,
                       .70 if companion else .72])
    # Deterministic drawing order prevents day-specific overplotting. Every
    # row is drawn once; this is neither downsampling nor synthetic expansion.
    ix = np.random.default_rng(47).permutation(len(xy))
    c = np.array([colors[v] for v in labels])
    points = ax.scatter(xy[ix, 0], xy[ix, 1], c=c[ix], s=4.0,
                        alpha=.92, linewidths=0, rasterized=True)
    assert len(points.get_offsets()) == len(xy)
    ax.set_xlabel('UMAP 1', labelpad=1)
    ax.set_ylabel('UMAP 2', labelpad=2)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ['top', 'right']:
        ax.spines[side].set_visible(False)
    for side in ['bottom', 'left']:
        ax.spines[side].set_color('#7D8B94')
        ax.spines[side].set_linewidth(.8)
    ax.margins(.025)
    handles = [Line2D([], [], color=colors[g], marker='o', linestyle='None',
                      markersize=7.5, label=g) for g in order]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.52, .012),
               ncol=4 if companion else 3, frameon=False, fontsize=font,
               handletextpad=.35, columnspacing=1.25, labelspacing=.55,
               borderaxespad=0)
    for ext in ['png', 'svg']:
        fig.savefig(OUT / f'{stem}.{ext}', dpi=160, facecolor='white')
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    path = ROOT / 'data/processed/fatbody.h5ad'
    a = ad.read_h5ad(path, backed='r')
    obs = a.obs[['author_cell_type', 'day']].copy()
    xy = np.asarray(a.obsm['X_umap']).copy()
    a.file.close()
    obs['author_cell_type'] = obs.author_cell_type.astype(str)
    assert len(obs) == 27726 and xy.shape == (27726, 2)
    assert np.isfinite(xy).all()
    assert set(obs.author_cell_type) == set(GROUPS)
    assert obs.day.value_counts().to_dict() == {7: 14326, 2: 13400}
    obs['display_group'] = obs.author_cell_type.map(GROUPS)
    obs['display_color'] = obs.display_group.map(COLORS)
    assert obs.display_group.notna().all()
    label_counts = pd.crosstab(obs.author_cell_type, obs.day).reindex(columns=[2, 7], fill_value=0)
    label_counts.columns = ['n_day2', 'n_day7']
    mapping = label_counts.reset_index()
    mapping['n_total'] = mapping.n_day2 + mapping.n_day7
    mapping['display_group'] = mapping.author_cell_type.map(GROUPS)
    mapping['display_color'] = mapping.display_group.map(COLORS)
    mapping.to_csv(OUT / 'fatbody_author_label_display_mapping.csv', index=False)
    grouped = mapping.groupby('display_group', sort=False)[['n_day2', 'n_day7', 'n_total']].sum().reindex(COLORS)
    grouped['display_color'] = grouped.index.map(COLORS)
    grouped.to_csv(OUT / 'fatbody_display_group_counts.csv', index_label='display_group')
    cells = obs.copy()
    cells.index.name = 'cell_barcode'
    cells['UMAP1'] = xy[:, 0]
    cells['UMAP2'] = xy[:, 1]
    cells.to_csv(OUT / 'fatbody_all_cells_umap.csv.gz', compression='gzip')
    render(xy, obs.display_group.to_numpy(), list(COLORS), COLORS,
           'fatbody_full_atlas_umap')
    # Full source-label companion: legend names correspond one-for-one to the
    # original source annotations and use 16 distinct categorical colors.
    full_order = list(mapping.sort_values(['display_group', 'author_cell_type']).author_cell_type)
    # Use unique, conventional categorical colors in this 16-label companion.
    cmap = plt.get_cmap('tab20')
    full_colors = {g: matplotlib.colors.to_hex(cmap(i)) for i, g in enumerate(full_order)}
    render(xy, obs.author_cell_type.to_numpy(), full_order, full_colors,
           'fatbody_full_atlas_16_labels', companion=True)
    n_by_type_day = label_counts
    common = n_by_type_day.index[(n_by_type_day >= 100).all(axis=1)].tolist()
    common_counts = n_by_type_day.loc[common].sum()
    assert len(common) == 11 and common_counts.to_list() == [13233, 13915]
    gran = n_by_type_day.loc['Hemocyte_Granulocyte']
    bar = [{'day': day, 'granulocyte_cells': int(gran[f'n_day{day}']),
            'common_11_type_cells': int(common_counts[f'n_day{day}']),
            'captured_fraction': float(gran[f'n_day{day}'] / common_counts[f'n_day{day}'])}
           for day in [2, 7]]
    pd.DataFrame(bar).to_csv(OUT / 'granulocyte_common_compartment_fractions.csv', index=False)
    result = {
        'input': 'data/processed/fatbody.h5ad',
        'input_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'embedding': 'saved X_umap; not recomputed or integrated',
        'n_plotted_cells': len(obs), 'n_source_labels': len(mapping),
        'n_visual_groups': len(COLORS),
        'day_counts': {str(k): int(v) for k, v in obs.day.value_counts().sort_index().items()},
        'labels': mapping.to_dict('records'),
        'groups': grouped.reset_index().to_dict('records'),
        'main_figure': 'results/evidence_v7/fatbody_full_atlas_umap.png',
        'full_label_companion': 'results/evidence_v7/fatbody_full_atlas_16_labels.png',
        'visual_grouping_only': True,
        'all_cells_plotted_once': True,
        'drawing_order_seed': 47,
        'granulocyte_bar': {'scope': '11 types with at least 100 cells on each day; proportions renormalized within this compartment',
                            'common_types': common, 'values': bar},
        'required_scope_caption': 'UMAP: all 27,726 fat-body cells. Bar: 11 shared types (13,233 / 13,915 cells).',
        'limitations': ['Display groups summarize author labels, not new cell annotations.',
                        'Captured fractions are not absolute tissue cell counts.',
                        'UMAP and fraction bar intentionally have different scopes.'],
    }
    PROV.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['n_plotted_cells', 'n_source_labels', 'n_visual_groups', 'day_counts', 'main_figure']}))


if __name__ == '__main__':
    main()
