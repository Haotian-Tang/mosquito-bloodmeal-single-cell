"""Create final scientific overview figures from saved analysis outputs.

This stage changes figure presentation only. Broad classes are deterministic
groupings of the authors' labels, not new cell-type assignments.
"""
from pathlib import Path
import argparse
import json
import os

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/matplotlib'))
os.environ.setdefault('NUMBA_CACHE_DIR', str(ROOT / '.cache/numba'))
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    args = parser.parse_args()
    root = args.root.resolve()
    out = root / 'results/final_figures'
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(root / 'results/tables/cell_metadata_and_qc.csv.gz')
    plt.rcParams.update({'font.size': 12, 'axes.spines.top': False,
                         'axes.spines.right': False, 'svg.fonttype': 'none',
                         'pdf.fonttype': 42})

    def save(fig, name):
        for ext in ['png', 'svg']:
            fig.savefig(out / f'{name}.{ext}', dpi=220, bbox_inches='tight')
        plt.close(fig)

    colors = ['#DC813A', '#187F89']
    metrics = ['n_counts', 'n_genes', 'pct_mt']
    labels = ['UMIs per cell', 'Detected genes', 'Mitochondrial UMI (%)']
    qc = []
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.6))
    for i, tissue in enumerate(['midgut', 'fatbody']):
        d = meta[meta.tissue == tissue]
        for ax, col, yl in zip(axes[i], metrics, labels):
            values = [d.loc[d.day == day, col].to_numpy() for day in [2, 7]]
            boxes = ax.boxplot(values, positions=[0, 1], widths=.42,
                               patch_artist=True, showfliers=False,
                               manage_ticks=False,
                               medianprops={'color': '#333333', 'linewidth': 1.6})
            for patch, color in zip(boxes['boxes'], colors):
                patch.set_facecolor(color)
            ax.set_xticks([0, 1], ['Day 2', 'Day 7'])
            ax.set_xlim(-.6, 1.6)
            ax.set_ylabel(yl)
            if col != 'pct_mt':
                ax.set_yscale('log')
            if col == 'n_counts':
                ax.set_title('Midgut' if tissue == 'midgut' else 'Abdominal fat body', loc='left')
            for day, v in zip([2, 7], values):
                qc.append({'tissue': tissue, 'day': day, 'metric': col,
                           'cells': len(v), 'median': float(np.median(v)),
                           'q25': float(np.quantile(v, .25)),
                           'q75': float(np.quantile(v, .75))})
    fig.tight_layout(h_pad=2)
    save(fig, 'qc_both_tissues')
    pd.DataFrame(qc).to_csv(out / 'qc_summary.csv', index=False)

    grouping = {}
    for tissue in ['midgut', 'fatbody']:
        a = ad.read_h5ad(root / f'data/processed/{tissue}.h5ad')
        if 'X_umap' not in a.obsm:
            raise ValueError('Run the baseline embedding stage before this figure stage')
        def broad(label):
            if tissue == 'midgut':
                if label.startswith('Enterocyte'): return 'Enterocytes'
                if label.startswith('Enteroendocrine'): return 'Enteroendocrine'
                if label.startswith('Intestinal_'): return 'Stem cells and enteroblasts'
                if label.startswith('Visceral_'): return 'Visceral muscle'
                if label == 'Hemocyte': return 'Hemocytes'
                return 'Cardia'
            if label.startswith('Trophocyte'): return 'Trophocytes'
            if label.startswith('Fat_body_Yolk'): return 'Fat-body-yolk cells'
            if label.startswith('Hemocyte'): return 'Hemocytes'
            if label.startswith('Oenocyte'): return 'Oenocytes'
            return 'Other associated types'
        labels_array = a.obs['author_cell_type'].astype(str).to_numpy()
        groups = np.array([broad(x) for x in labels_array])
        grouping[tissue] = {x: broad(x) for x in sorted(set(labels_array))}
        classes = sorted(set(groups))
        palette = dict(zip(classes, plt.get_cmap('tab10').colors))
        xy = a.obsm['X_umap']
        order = np.random.default_rng(42).permutation(len(groups))
        fig, ax = plt.subplots(figsize=(8.1, 5.4))
        for group in classes:
            ix = order[groups[order] == group]
            ax.scatter(xy[ix, 0], xy[ix, 1], s=3, alpha=.6,
                       c=[palette[group]], label=group, linewidths=0,
                       rasterized=True)
        ax.set(title=('Midgut' if tissue == 'midgut' else 'Fat body') +
               ' author cell classes on unintegrated UMAP', xlabel='UMAP 1', ylabel='UMAP 2')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.legend(loc='upper center', bbox_to_anchor=(.5, -.08), ncol=2,
                  fontsize=11, frameon=False, markerscale=3)
        fig.tight_layout()
        save(fig, tissue + '_broad_reference_umap')

    examples = pd.read_csv(root / 'results/tables/extension_selected_examples_depth.csv')
    e = examples[examples.gene_id == 'AAEL008658'].set_index('method').loc[
        ['Original', 'Exact 500', 'Exact 1000']]
    fig, ax = plt.subplots(figsize=(8.1, 3.8))
    x = np.arange(3)
    ax.set_axisbelow(True)
    ax.yaxis.grid(color='#E5E5E5', linewidth=.8)
    for values, dx, color, name in [
        (e.observed_log2_ratio, -.18, '#727C82', 'Observed mixture'),
        (e.standardized_log2_ratio, .18, '#187F89', 'Fixed mixture')]:
        bars = ax.bar(x + dx, values, width=.33, color=color, label=name)
        for bar, value in zip(bars, values):
            ax.text(bar.get_x()+bar.get_width()/2, value+.02, f'{value:.2f}',
                    ha='center', va='bottom', fontsize=11)
    ax.set_xticks(x, ['Original counts', 'Exact 500 UMIs', 'Exact 1,000 UMIs'])
    ax.set_ylabel('Regularized log2 expression ratio')
    ax.set_ylim(0, .9)
    ax.set_title('Fat-body AAEL008658: observed and fixed-composition contrasts')
    ax.legend(frameon=False, ncol=2, loc='upper center')
    fig.tight_layout()
    save(fig, 'composition_depth_example')

    scope = pd.read_csv(root / 'results/tables/extension_scope_coverage.csv')
    coverage = scope[scope.scope == 'original common compartment'].copy()
    coverage.to_csv(out / 'common_compartment_coverage.csv', index=False)
    summary = {'cells': int(len(meta)), 'host_genes': 19763,
               'one_pool_per_tissue_day': True,
               'author_types': {'midgut': 13, 'fatbody': 16},
               'common_types': {'midgut': 6, 'fatbody': 11},
               'broad_grouping_is_visual_only': grouping,
               'technical_depth_targets': [500, 1000],
               'biological_DE_pvalues': False,
               'robust_direction_reversals': 0,
               'qc_summary_file': 'results/final_figures/qc_summary.csv',
               'composition_example': e.reset_index().to_dict('records')}
    (root / 'provenance/final_overview_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps({'status': 'complete', 'output': str(out), 'cells': len(meta)}))


if __name__ == '__main__':
    main()
