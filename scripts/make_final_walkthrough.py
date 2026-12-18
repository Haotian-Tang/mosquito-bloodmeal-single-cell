"""Build an executed inspection notebook for the final analysis outputs.

Cells inspect existing results rather than rerunning expensive analysis stages.
The outputs are executed as ordinary Python with a shared namespace.
"""
from pathlib import Path
import contextlib
import io
import json
import os

ROOT=Path(__file__).resolve().parents[1]
cells=[]
namespace={}
def md(text):
    cells.append({'cell_type':'markdown','metadata':{},'source':text.splitlines(True)})
def code(text):
    out=io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(compile(text,'<final inspection cell>','exec'),namespace)
    cells.append({'cell_type':'code','metadata':{},'source':text.splitlines(True),
                  'execution_count':sum(c['cell_type']=='code' for c in cells)+1,
                  'outputs':[{'output_type':'stream','name':'stdout','text':out.getvalue().splitlines(True)}]})
os.chdir(ROOT)
md('''# Mosquito bloodmeal final project

**Research question:** Are immune-associated expression contrasts shared across genes and cell populations? Within the captured day-7 granulocytes, how do immune/cuticle gene associations change when observed profiles are pooled or conditioned on?

This notebook provides an executed route through the final results. It reads the included count assets and result tables. The report and slides are in `deliverables/`; `README.md` contains reproduction commands.

**Experimental limit:** one pooled library per tissue and timepoint. Captured cells and molecular subsampling draws do not create independent biological replicates. Reported candidates are descriptive and exploratory.
''')
code(r'''from pathlib import Path
import json
import numpy as np
import pandas as pd
ROOT = Path.cwd()
assert (ROOT/'run_all.py').exists(), 'Open the notebook with the project root as the working directory.'
T = ROOT/'results/tables'
P = ROOT/'provenance'
I = ROOT/'results/immune_candidates'
E = ROOT/'results/external'
qc = pd.read_csv(T/'input_reconciliation.csv')
print(qc[['sample_id','tissue','day','retained_cells']].to_string(index=False))
print('Total retained cells:', int(qc.retained_cells.sum()))
print('Seven paired organs per tissue at each day, pooled before measurement; 14 mosquitoes in total.')
''')
md('''## 1. Count recovery and normalization

The integer matrices retain the authors' final atlas barcodes and host genes. Author annotations are reference labels. CP10K divides a gene's count by the cell's total host UMIs and multiplies by 10,000. Zero means no observed UMI, not a resting-state baseline. Log1p-CP10K is used for exploratory embeddings; the composition accounting uses **linear** per-cell CP10K means.
''')
code(r'''import anndata as ad
a = ad.read_h5ad(ROOT/'data/processed/midgut_counts.h5ad')
gene = 'AAEL004522'
j = a.var_names.get_loc(gene)
positive = np.flatnonzero(np.asarray(a.X[:,j].toarray()).ravel() > 0)
i = int(positive[0])
row = a.X[i].tocsr()
raw = int(row[0,j])
total = int(row.sum())
cp10k = raw / total * 10000
print('Example observed cell:', a.obs_names[i])
print(f'{gene}: {raw} UMI / {total} host UMIs * 10,000 = {cp10k:.4f} CP10K')
print('Matrix:', a.shape, 'cells x host genes')
print('Author counts agree:', np.array_equal(np.asarray(a.X.sum(axis=1)).ravel(), a.obs.author_n_counts))
del a, row
''')
md('''## 2. Quality metrics and reference cell classes

Day 7 midgut cells have higher captured UMI/gene counts than day 2. Those differences can include RNA content, capture and sequencing effects. They motivate technical matching, but do not themselves identify the cause. Unintegrated UMAP displays expression structure; day and library remain confounded.

![Quality metrics](results/final_figures/qc_both_tissues.png)

![Midgut broad reference classes](results/final_figures/midgut_broad_reference_umap.png)
''')
code(r'''q = pd.read_csv(ROOT/'results/final_figures/qc_summary.csv')
print(q[['tissue','day','metric','cells','median']].to_string(index=False))
''')
md('''## 3. Selected temporal patterns from the atlas reanalysis

EC-like 1 is an author-defined midgut reference population. Lipase 1 and CHYM decrease, whereas GAM1/gambicin increases. These selected patterns reproduce or quantify observations already represented in the source study. They do not establish a general switch of all digestive or immune genes.

![Selected EC-like 1 genes](results/figures/main_three_gene_story.png)
''')
code(r'''story = pd.read_csv(T/'illustrative_EC_like1_gene_changes.csv')
print(story[['name','gene_id','mean_CP10K_day2','mean_CP10K_day7','log2_CPM_ratio_7_vs_2']].to_string(index=False))
''')
md(r'''## 4. Composition standardization and exact accounting

Within reference types with at least 100 cells at both days, let $p_{kt}$ denote the captured proportion and $\mu_{kt}$ the mean linear per-cell CP10K. Proportions are renormalized inside this common compartment.

$$\Delta = \sum_k p_{k7}\mu_{k7}-\sum_k p_{k2}\mu_{k2}=C+W$$
$$C=\sum_k(p_{k7}-p_{k2})(\mu_{k7}+\mu_{k2})/2$$
$$W=\sum_k(p_{k7}+p_{k2})(\mu_{k7}-\mu_{k2})/2$$

Using midpoint proportions for both endpoints gives a standardized difference equal to $W$. This is accounting of observed associations. The within-type term can still include library effects and changes among states inside the reference type.
''')
code(r'''b = pd.read_csv(T/'fatbody_composition_state_decomposition.csv.gz').set_index('gene_id')
genes = ['AAEL008658','AAEL023187']
cols = ['observed_mean_day2','observed_mean_day7','observed_log2_ratio',
        'standardized_log2_ratio','composition_component','within_type_component']
print(b.loc[genes,cols].to_string())
err = np.abs(b.observed_delta-b.composition_component-b.within_type_component).max()
print('Maximum accounting-identity error:', float(err))
print('Common reference types: 6 midgut; 11 fat body.')
''')
md('''## 5. Technical matching and the LRIM16 illustration

AAEL008658/LRIM16 has a larger observed than fixed-mixture increase. Matching molecules to 500 or 1,000 UMIs preserves a similar contrast magnitude. However, the gene fails the inherited 500-UMI detection-eligibility gate in the common mixture, so it is retained as an illustration rather than a fully passing candidate. No robust direction-reversal candidate emerged from the stricter prior screen.

![Observed and fixed-mixture contrast](results/final_figures/composition_depth_example.png)
''')
code(r'''example = pd.read_csv(T/'extension_selected_examples_depth.csv')
print(example[example.gene_id.eq('AAEL008658')].to_string(index=False))
print('\nStrict robust direction reversals:')
print(pd.read_csv(T/'extension_summary.csv')[['tissue','robust_reversals']].to_string(index=False))
''')
md('''## 6. Post-midterm immune-candidate prioritization

The final screen uses source mosquito immune-set membership, informative annotation, original effect/eligibility rules, and eligibility plus directional agreement in at least four of five exact-depth draws at **both** depths. The protocol was written after inspecting the earlier results and is exploratory. Passing candidates are not validated DEGs, and the gates do not control FDR.

![Immune screen](results/immune_candidates/immune_candidate_composition_and_depth.png)
''')
code(r'''summary = json.loads((P/'immune_candidate_summary.json').read_text())
for key in ['source_immune_members','members_in_count_matrix',
            'original_eligible_and_effect_gate','passes_exploratory_screen',
            'LRIM16_passes_screen']:
    print(key, ':', summary[key])
passing = pd.read_csv(I/'immune_candidates_passing.csv').fillna('')
print('\nPassing annotated candidates:')
print(passing[['gene_id','abbreviation','description','observed_log2_ratio',
               'standardized_log2_ratio','failed_gates']].to_string(index=False))
assert len(passing) == summary['passes_exploratory_screen']
''')
md('''## 7. Immune genes have mixed directions within captured granulocytes

The selected panel comprises the top two ranked passing annotated candidates and LRIM16 retained for comparison. This follow-up does not infer new granulocyte subtypes. All retained granulocytes qualify at 500 and 1,000 original UMIs, so this panel's depth-qualified subsets do not change the captured cells. Candidate expression also occurs in other reference types. Such cross-type expression does not independently diagnose ambient RNA.

![Granulocyte expression and detection](results/immune_candidates/granulocyte_expression_and_detection.png)
''')
code(r'''panel = pd.read_csv(I/'granulocyte_selected_gene_summary.csv')
original = panel[panel.condition.eq('All retained cells')]
print(original[['gene_id','day','n_cells','mean_CP10K','fraction_detected']].to_string(index=False))
coverage = pd.read_csv(I/'granulocyte_depth_coverage.csv')
assert coverage.n_qualified.eq(coverage.n_all_granulocytes).all()
print('\nAll granulocytes qualify at both depths:', True)
''')
if (ROOT/'provenance/revision_cell_states_summary.json').exists():
    md('''## 8. Revision expression landscape and cross-type contrasts

The MA plots show effect size versus observed abundance. Colors flag descriptive effect/direction rules rather than significance. A volcano plot would require an inferential axis that these unreplicated temporal libraries do not support. The immune heatmap compares effects within each reference type and does not compare absolute RNA abundance between types.

![Granulocyte MA](results/revision/expression_granulocyte_MA_main.png)

![Immune contrasts across reference types](results/revision/expression_immune_effect_heatmap_main.png)
''')
    code(r'''R = ROOT/'results/revision'
print(pd.read_csv(R/'expression_MA_summary.csv').to_string(index=False))
effect_panel=pd.read_csv(R/'expression_immune_heatmap_main_values.csv')
print('\nSelected within-type effects (log2 summed-count CPM ratio):')
print(effect_panel[['gene_id','cell_type','eligible_gene','log2_CPM_ratio_7_vs_2','technically_consistent_candidate']].to_string(index=False))
''')
    md('''## 9. Provisional states and complete day/library separation

Granulocyte-only normalization, HVGs, PCA, neighbors, Leiden and UMAP produce three operational clusters. All day-2 cells are in G0, while G1 and G2 contain only day-7 cells. The same shared coordinates are colored two ways below. This does not establish new biological types, validated immune states, transitions or a lineage.

The source paper already described Gra-Cut, a cuticle-associated granulocyte profile with reduced granulocyte markers. This clustering and marker display reanalyzes that known pattern; it does not discover a new population.

![State and day/library UMAP](results/revision/granulocyte_state_umap_main.png)

![Selected source-annotated transcripts](results/revision/granulocyte_state_dotplot_main.png)
''')
    code(r'''states=json.loads((P/'revision_cell_states_summary.json').read_text())
print(pd.read_csv(R/'granulocyte_state_day_counts_and_depth.csv').to_string(index=False))
print('\nDescriptive associations:',json.dumps(states['day_and_depth_associations'],indent=2))
print('\nClustering sensitivity:')
print(pd.read_csv(R/'granulocyte_state_clustering_sensitivity.csv').to_string(index=False))
''')
    md('''## 10. Temporal state-mixture accounting is not estimable

A fixed-state comparison requires states observed in both days. At the rule of at least 30 cells per state and day, there are no common states and coverage is zero at both endpoints. An unobserved state mean is unknown, not zero. The pipeline preserves this non-estimability rather than extrapolating state identities or forcing a temporal correction.
''')
    code(r'''scope=json.loads((P/'revision_cell_states_mixture_scope.json').read_text())
print(json.dumps(scope,indent=2))
print(pd.read_csv(R/'granulocyte_state_temporal_mixture_estimability.csv')[['gene_id','status','day2_coverage','day7_coverage']].to_string(index=False))
assert not scope['temporal_state_mixture_estimable']
''')
    md('''## 11. Heterogeneity within the same day-7 library

Within day 7, G2 has more cuticle-associated transcripts and lower LRIM16/NimB2 expression than G1. Exact 1,000-UMI matching checks directions using the same original labels. Small VLG-1 or LYSC4 contrasts are not promoted as strong state effects. The source of cuticle-associated RNA remains unresolved: these data do not diagnose ambient RNA, co-isolation or a new subtype. Marker ranking and checking on the same clustered cells are not independent biological validation.
''')
    code(r'''g=pd.read_csv(R/'granulocyte_day7_G2_vs_G1_summary.csv')
print(g[['gene_id','n_G1','n_G2','mean_CP10K_G1','mean_CP10K_G2','log2_ratio_G2_vs_G1','median_exact1000_log2_ratio','exact1000_direction_agreement']].to_string(index=False))
''')
    if (ROOT/'results/revision/granulocyte_day7_gene_violins.png').exists():
        md('''The same-library distribution view below displays the observed cells, not independent biological replicate distributions.

![Day-7 profile distributions](results/revision/granulocyte_day7_gene_violins.png)
''')
        code(r'''print(pd.read_csv(R/'granulocyte_day7_violin_summary.csv')[['gene_id','state','n_cells','mean_CP10K','fraction_detected','median_log1p_CP10K']].to_string(index=False))
''')

if (ROOT/'results/revision/granulocyte_gene_association_wide.csv').exists():
    md('''## 12. Pooled gene associations versus within-profile associations

This additional question follows the source study's already described Gra-Cut profile. Across all day-7 granulocytes, selected immune/cuticle transcript pairs have negative Spearman correlations. These coefficients are much weaker within G1/G2 or after removing profile-specific average ranks. No co-detection filter is applied, and all zeros remain in the analysis.

Profile-adjusted rank correlation correlates residuals after regressing each globally ranked gene on an intercept and the profile indicator. It is not an average of within-profile coefficients and is not an additive decomposition of correlation. Five exact 1,000-UMI draws assess molecular-depth sensitivity with the original labels fixed.

![Gene association sensitivity](results/revision/granulocyte_gene_association_scatter_summary.png)
''')
    code(r'''wide=pd.read_csv(R/'granulocyte_gene_association_wide.csv')
print(wide[['pair_label','pooled_rho','within_G1_rho','within_G2_rho',
            'profile_adjusted_rank_correlation','leave_four_genes_out_adjusted_r',
            'exact1000_median_pooled_rho','exact1000_median_profile_adjusted',
            'exact1000_median_leave_four_genes_out_adjusted_r']].to_string(index=False))
assert len(wide)==4
print('\nSame-library comparison: all 2554 day-7 granulocytes, including zeros.')
''')
    md('''The labels were learned from these expression measurements. A sensitivity excludes the four tested genes from the HVG set and refits the graph. Conditional coefficients remain less negative than pooled coefficients, but become more negative than under the original partition. This dependence on the partition matters: leaving the four genes out reduces direct feature reuse but does not make the labels independent.

Shared normalization denominators, many tied zero ranks, unresolved RNA origin and expression-derived profiles prevent a regulatory interpretation. The result supports checking captured-profile mixture before interpreting pooled gene associations. It does not establish a causal trade-off, a percentage of correlation explained, or absence of within-profile regulation.
''')
    code(r'''feature_check=json.loads((P/'revision_gene_association_feature_exclusion.json').read_text())
print(json.dumps(feature_check,indent=2))
checks=json.loads((P/'revision_gene_association_checks.json').read_text())
print('\nStage-26 internal checks:',checks['status'])
print('Profile/depth-adjusted sensitivity:')
print(wide[['pair_label','profile_depth_adjusted_rank_correlation']].to_string(index=False))
''')

md('''## 13. Independent published bulk-gut context

The Hixson et al. resource supplies independently collected published TPM profiles and anatomical context. Its early gut time course reaches 48 hours, not day 7, and measures bulk gut rather than EC-like 1 or granulocytes. Directional agreement over **24 to 48 hours** is contextual support and cannot validate the day-2 to day-7 single-cell contrast. Curated supplemental profiles do not provide replicate-level counts for this comparison, so this stage does not fit DESeq2 or derive new p-values.
''')
code(r'''required = ['candidate_exact_ID_mapping.csv','candidate_24_to_48h_contrasts.csv',
            'candidate_anterior_posterior_TPM.csv','source_replicate_design.csv']
assert all((E/name).exists() for name in required), 'Run scripts/21_external_comparison.py before rebuilding this notebook.'
print('Exact gene-ID mapping:')
print(pd.read_csv(E/required[0])[['gene_id','exact_AAEL_match','timecourse_available','status']].to_string(index=False))
print('\nIndependent early bulk-gut contrasts:')
print(pd.read_csv(E/required[1])[['gene_id','TPM_24h','TPM_48h',
                               'log2_TPM_ratio_48_vs_24_plus1','interpretation']].to_string(index=False))
print('\nGAM1 anterior/posterior gut context:')
print(pd.read_csv(E/required[2]).to_string(index=False))
''')
md('''## 14. Reproduction and interpretation limits

The final report combines atlas reanalysis, expression landscapes, exploratory captured-profile comparisons and the pooled-versus-conditional association question. Earlier exact composition accounting, immune-candidate prioritization and the qualified independent-data comparison remain supporting analyses. The source study already reported the cuticle-associated profile, and the decomposition algebra is not a new method. No causal time mechanism, regulatory mechanism, organism-wide immune activation or experimental validation is claimed.

- One pooled library per tissue and day means biological time effects remain inseparable from library effects.
- Captured fractions are not absolute organ cell abundances.
- Endogenous PCLV differs between the source timepoints, and host-only matrices do not provide per-cell viral loads here.
- Technical matching and threshold checks assess choices within these observations; they do not supply biological uncertainty.
- Independently processed pools and matched later timepoints would be needed for a stronger time-effect test.
''')
code(r'''records=['VALIDATION.json','EXTENSION_VALIDATION.json','provenance/PORTABLE_VALIDATION.json','provenance/FINAL_ANALYSIS_VALIDATION.json']
if (P/'REVISION_VALIDATION.json').exists():records.append('provenance/REVISION_VALIDATION.json')
for name in records:
    record = json.loads((ROOT/name).read_text())
    print(name, record['status'], record['checks'], 'internal checks')
print('\nInspect only: python run_all.py --mode validate')
print('Final stages: python run_all.py')
print('All downstream: python run_all.py --mode analysis')
print('Public raw-count recovery: python run_all.py --download')
''')
nb={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
                            'language_info':{'name':'python','version':'3.12'}},
    'nbformat':4,'nbformat_minor':5}
for i,cell in enumerate(nb['cells']):cell['id']=f'final-{i:03d}'
out=ROOT/'Final_Project_Walkthrough.ipynb'
out.write_text(json.dumps(nb,indent=2,ensure_ascii=False))
print('Wrote',out.name,'with',sum(c['cell_type']=='code' for c in cells),'executed inspection cells')
