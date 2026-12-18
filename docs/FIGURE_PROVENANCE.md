# Reproduction of the current report's five figures

`python reproduce.py --mode figures` checks downstream arithmetic and runs the unchanged `scripts/53_prepare_report_figures.py`. Its `results/report_v9/manifest.json` lists the ten required source files with hashes. No H5AD file, private presentation template or artifact-authoring runtime is needed for this route.

| Figure | Included inputs | Upstream preparation from the original analysis |
| --- | --- | --- |
| 1: design | `assets/feedback_v7/large_cup_three_feeding.png`, `pool_7_females.png`; fixed source-design counts in 53 | Original SVG artwork and `render_icons.cjs`; library counts checked in `results/tables/input_reconciliation.csv`. The feeder is a generic schematic. |
| 2: full atlas and captured fractions | `results/evidence_v7/fatbody_all_cells_umap.csv.gz`; `provenance/atlas_v7_data.json`, `atlas_v8_label_audit.json`, `story_v3_data.json` | `02_explore.py` computes the unintegrated embedding; `47_prepare_full_atlas_view.py` exports all 27,726 cells, 16→9 display mapping; `50_prepare_labeled_atlas.py` audits label anchors and dominant day regions. `36_prepare_story_figures.py` supplies fractions within the 11-type compartment. |
| 3: within-type means | `provenance/evidence_v5_data.json`; `results/evidence_v5/all_11_type_accounting.csv` | `07_composition_state.py` computes all-gene type means/contributions from the integer layer; `36_prepare_story_figures.py` selects NimB2/VLG-1; `41_prepare_expression_evidence.py` checks all 11 types and prepares three displayed type means. |
| 4: actual versus standardized means and C/W | Same evidence/story JSON and 11-type CSV | Same 07→36→41 chain. Each endpoint's proportions and linear CP10K means remain available; 53 and `verify_reported_results.py` independently recompute actual/same-mixture means and the exact identity. |
| 5: digestive comparator | `provenance/digestion_v6_data.json`; `results/evidence_v6/lipase1_six_type_accounting.csv` | 07 writes `midgut_prior_gene_decomposition.csv` and type contributions; `44_prepare_digestive_evidence.py` verifies the Lipase 1 rows, six-type scope and ten original depth draws. |

The large upstream files `extension_cell_type_contributions.csv.gz`, `extension_exact_depth_draws.csv.gz` and full decomposition tables are not bundled in this GitHub release. Full count-level analysis regenerates them. Exact selected draw rows are retained in `results/reported/depth_draws_selected_genes.csv`, with the original full-table hash and selection recorded in `provenance/release_source_files.json`.

The source paper's annotations are inherited. The nine display groups are not newly inferred clusters. Day and library remain confounded, and the one day-2 oenocyte in the predominantly day-7 region remains plotted. Granulocyte outlines are visual emphasis, not confidence regions or classification boundaries.

Frozen-table verification checks the report's downstream numerical calculations. It does not recreate the absent count matrices or independently check each type mean against integer counts. That stronger, more expensive route is available through `fetch` and `analysis`.
