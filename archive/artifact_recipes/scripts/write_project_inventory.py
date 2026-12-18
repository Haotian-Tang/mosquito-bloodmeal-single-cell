"""Write a relative-path inventory of code, data and scientific output coverage."""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
excluded={'.cache','.build','__pycache__','node_modules','.venv','.git','exports'}
files=[p for p in sorted(ROOT.rglob('*')) if p.is_file() and not any(x in excluded for x in p.relative_to(ROOT).parts)
       and not any(x.startswith('.chart-data-') for x in p.relative_to(ROOT).parts)
       and p.name not in ['project_inventory.json','SHA256SUMS.txt']]
coverage={
    '00_extract_supplements.py':['data/gene_annotation.csv','data/gene_sets.json','data/gene_set_membership.csv'],
    '01_prepare.py':['data/processed/midgut_counts.h5ad','data/processed/fatbody_counts.h5ad','results/tables/input_reconciliation.csv'],
    '02_explore.py':['data/processed/midgut.h5ad','data/processed/fatbody.h5ad','results/figures/*umap*','results/figures/*qc_metrics*'],
    '03_temporal_effects.py':['results/tables/*temporal_effects*','results/tables/*temporal_candidates*','results/figures/main_three_gene_story.*'],
    '04_programs.py':['results/tables/temporal_program_scores.csv','data/processed/*cell_program_scores.csv.gz'],
    '07_composition_state.py':['results/tables/*composition_state_decomposition*','results/tables/extension_exact_depth_draws.csv.gz'],
    '08_scope_sensitivity.py':['results/tables/extension_scope_sensitivity*'],
    '20_immune_candidates.py':['results/immune_candidates/*','provenance/immune_candidate_*'],
    '21_external_comparison.py':['data/external/*','results/external/*','provenance/external_*'],
    '22_final_figures.py':['results/final_figures/*','provenance/final_overview_summary.json'],
    '23_cell_states.py':['results/revision/granulocyte_state*','results/revision/granulocyte_exploratory_states.h5ad','results/revision/granulocyte_day7_G2*','provenance/revision_cell_states*'],
    '24_expression_landscape.py':['results/revision/expression_*','provenance/revision_expression*'],
    '25_profile_distributions.py':['results/revision/granulocyte_day7_gene_violins.*','results/revision/granulocyte_day7_violin*','provenance/revision_profile_distributions*'],
    '26_gene_associations.py':['results/revision/granulocyte_gene_association*','provenance/revision_gene_association*'],
    'make_final_walkthrough.py':['Final_Project_Walkthrough.ipynb'],
    '30_build_final_report.py':['deliverables/Mosquito_Final_Report.docx','deliverables/Mosquito_Final_Report.html'],
    '31_build_final_slides.mjs':['deliverables/Mosquito_Final_Presentation.pptx','provenance/presentation_timing_and_script.json'],
    '32_build_guide.py':['deliverables/PROJECT_GUIDE_ZH.html','provenance/chinese_guide_checks.json'],
    '33_build_revision_guide.py':['deliverables/PROJECT_GUIDE_ZH_Dec08.html','provenance/revision_guide_checks.json'],
    '34_build_revision_slides.mjs':['deliverables/Mosquito_Final_Presentation_Dec08.pptx','provenance/revision_presentation_timing_and_script.json'],
    '35_build_revision_report.py':['deliverables/Mosquito_Final_Report_Dec08.docx','deliverables/Mosquito_Final_Report_Dec08.html'],
    '06_validate.py':['VALIDATION.json'],
    '10_validate_extension.py':['EXTENSION_VALIDATION.json'],
    'validate_portable.py':['provenance/PORTABLE_VALIDATION.json'],
    'validate_final_analysis.py':['provenance/FINAL_ANALYSIS_VALIDATION.json'],
    'validate_revision.py':['provenance/REVISION_VALIDATION.json']}
record={'schema_version':1,'paths_relative_to':'project root','script_output_coverage':[],
        'files':[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size} for p in files],
        'counts':{'python_scripts':len(list((ROOT/'scripts').glob('*.py'))),
                  'node_authoring_recipes':len(list((ROOT/'scripts').glob('3*.mjs'))),
                  'notebooks':len(list(ROOT.glob('*.ipynb'))),
                  'tables_csv':len(list((ROOT/'results').rglob('*.csv')))+len(list((ROOT/'results').rglob('*.csv.gz'))),
                  'figures_png':len(list((ROOT/'results').rglob('*.png')))},
        'interpretation':'Inventory and code/output traceability only; validation results have their own scoped records.'}
for script,patterns in coverage.items():
    matching=sorted({p.relative_to(ROOT).as_posix() for pattern in patterns for p in ROOT.glob(pattern) if p.is_file()})
    record['script_output_coverage'].append({'script':'scripts/'+script,'present':(ROOT/'scripts'/script).exists(),
                                            'output_patterns':patterns,'existing_outputs':matching})
(ROOT/'provenance/project_inventory.json').write_text(json.dumps(record,indent=2))
print(json.dumps({'inventory_files':len(files),**record['counts']},indent=2))
