"""Create a lightweight notebook with outputs executed as ordinary Python cells."""
from pathlib import Path
import json,io,contextlib,os
ROOT=Path(__file__).resolve().parents[1]
cells=[];namespace={}
def md(text):cells.append(dict(cell_type='markdown',metadata={},source=text.splitlines(True)))
def code(text):
    capture=io.StringIO()
    with contextlib.redirect_stdout(capture):exec(compile(text,'walkthrough_cell','exec'),namespace)
    out=capture.getvalue()
    cells.append(dict(cell_type='code',execution_count=sum(c['cell_type']=='code' for c in cells)+1,
        metadata={},source=text.splitlines(True),outputs=[dict(output_type='stream',name='stdout',text=out.splitlines(True))] if out else []))
os.chdir(ROOT)
md('''# After the bloodmeal: a mosquito single-cell project

**Question:** How do digestive, metabolic and immune expression programs differ between days 2 and 7?

This notebook guides inspection of the completed analysis. All code-cell outputs below were
executed as ordinary Python during packaging. For the full illustrated report, open `REPORT.html`.

**Design limit:** one pooled library per tissue–timepoint. We report observed effects, not
population-level FDR-significant temporal DEGs. Individual cells are not biological replicates.
''')
code('''from pathlib import Path
import json
import pandas as pd
ROOT = Path.cwd()
assert (ROOT / 'REPORT.html').exists(), 'Open this notebook from the project root.'
T = ROOT / 'results/tables'
print('Project:', ROOT.name)
print(pd.read_csv(T / 'input_reconciliation.csv')[['sample_id','tissue','day','retained_cells','max_author_UMI_difference']].to_string(index=False))
''')
md('''## 1. Re-run the pipeline (optional)

On a fresh compact package, create the environment from `requirements.lock.txt` and run
`python run_all.py --download`. The cell below is opt-in to avoid unexpectedly downloading matrices.
No FASTQ alignment is performed. Raw matrix inputs and source annotations are verified by hashes.
''')
code('''RUN_PIPELINE = False
if RUN_PIPELINE:
    import subprocess, sys
    subprocess.run([sys.executable, 'run_all.py', '--download'], check=True)
else:
    print('Inspecting existing outputs. Set RUN_PIPELINE=True to download/verify inputs and recompute.')
''')
md('''## 2. Cell identities and exploratory structure

Author cell identities are inherited reference labels. The UMAP below is recomputed from
uncorrected normalized counts. Day-based integration is omitted because day and library are confounded.

![Midgut cell types](results/figures/midgut_umap_author_cell_type.png)
''')
code('''summary = pd.read_csv(T / 'contrast_eligibility.csv')
print(summary.to_string(index=False))
print('Eligible within-type contrasts:', int(summary.eligible.sum()))
''')
md('''## 3. Two observed gene-expression endpoints

The illustrative EC-like 1 results distinguish individual digestive genes from an antimicrobial gene.
Lines join the observed summaries only. They do not estimate expression at intermediate days.

![Three observed gene changes](results/figures/main_three_gene_story.png)
''')
code('''story = pd.read_csv(T / 'illustrative_EC_like1_gene_changes.csv')
print(story[['name','gene_id','mean_CP10K_day2','mean_CP10K_day7','log2_CPM_ratio_7_vs_2']].to_string(index=False))
''')
md('''## 4. Inspect a selected cell type's candidate genes

These are effect-size candidates, not significant DEGs. Change `cell_type` or `tissue` below.
Positive CPM ratios mean higher observed expression in the day-7 library.
''')
code('''tissue = 'midgut'
cell_type = 'Enterocyte_like_1'
effects = pd.read_csv(T / f'{tissue}_temporal_candidates.csv').fillna('')
chosen = effects[effects.cell_type.eq(cell_type) & effects.technically_consistent_candidate].copy()
chosen['absolute_effect'] = chosen.log2_CPM_ratio_7_vs_2.abs()
print(chosen.nlargest(12, 'absolute_effect')[['gene_id','abbreviation','description','log2_CPM_ratio_7_vs_2','balanced_cell_sign_agreement']].to_string(index=False))
''')
md('''## 5. Digestive, metabolic and immune programs

Scores use published mosquito gene sets. They are relative expression summaries, not biochemical activity.
The following comparison is particularly important: a broad peptidase score changes direction after
count thinning, even though selected individual digestion-marker genes decline under the gene checks.

![Program depth sensitivity](results/figures/midgut_program_depth_sensitivity.png)
''')
code('''programs = pd.read_csv(T / 'temporal_program_scores.csv')
sensitivity = pd.read_csv(T / 'temporal_program_sensitivity.csv')
sel = sensitivity.tissue.eq('midgut') & sensitivity.cell_type.eq('Enterocyte_like_1')
sel &= sensitivity.program.str.contains('Peptidases|Lipid Digestion|Effector Molecules|Oxidative_phosphorylation', regex=True)
print(sensitivity.loc[sel, ['program','original_delta','restricted_original_delta','thinned_delta','direction_agreement']].to_string(index=False))
print()
print('All-program depth diagnostic:')
print(pd.read_csv(T / 'program_depth_sensitivity_summary.csv').to_string(index=False))
''')
md('''## 6. What the analysis can conclude

- Specific gene expression profiles differ between the two measured libraries within reference cell types.
- Some gene-level directions survive the chosen technical checks; this is not biological replication.
- Program-level results in the midgut are especially sensitive to capture depth.
- Independent pools, more sampling times, balanced batches and targeted assays are needed for causal,
  continuous-time or population-level conclusions.

See `METHODS.md` for exact formulas and filters, and `REPORT.html` for the full narrative.
''')
md('''## 7. Additional exploration: composition versus within-type change

The baseline above mainly reproduces/reanalyzes the paper. The new analysis asks
whether an aggregate expression contrast reflects a different captured cell mixture,
or expression differences within the same reference types. It uses an exact symmetric
accounting identity on linear CP10K, not a causal decomposition or a new statistical method.

![Contributors to an immune-associated aggregate signal](results/figures/extension_immune_gene_contributors.png)
''')
code('''decomposition = pd.read_csv(T / 'fatbody_composition_state_decomposition.csv.gz')
selected = decomposition[decomposition.gene_id.isin(['AAEL008658','AAEL023187'])]
print(selected[['gene_id','description','observed_log2_ratio','standardized_log2_ratio','composition_component','within_type_component']].to_string(index=False))
print()
print('Strict reversal screen (negative results retained):')
print(pd.read_csv(T / 'extension_summary.csv').to_string(index=False))
''')
md('''The fat-body immune-protein example is predominantly associated with the captured
granulocyte mixture. An uncharacterized masked-change candidate needs annotation
and independent experiments. No gene passes the strict primary direction-reversal rule.
The midgut fibulin illustration is sensitive to the depth-qualified cell subset.

![Repeated exact molecule matching](results/figures/extension_selected_examples_depth.png)
''')
code('''print(pd.read_csv(T / 'extension_selected_candidate_recurrence.csv').to_string(index=False))
extension_validation = json.loads((ROOT / 'EXTENSION_VALIDATION.json').read_text())
print('Extension arithmetic checks:', extension_validation['status'], extension_validation['checks'])
''')
code('''validation = json.loads((ROOT / 'VALIDATION.json').read_text())
print('Internal validation:', validation['status'])
print('Completed checks:', validation['checks'])
print('External biological validation:', validation['external_biological_validation'])
''')
notebook=dict(cells=cells,metadata=dict(kernelspec=dict(display_name='Python 3',language='python',name='python3'),
    language_info=dict(name='python',version='3.12')),nbformat=4,nbformat_minor=5)
for i,c in enumerate(cells):c['id']=f'mosquito-{i:02d}'
(ROOT/'Mosquito_Bloodmeal_walkthrough.ipynb').write_text(json.dumps(notebook,indent=1))
print('Created walkthrough with',sum(c['cell_type']=='code' for c in cells),'executed code cells.')
