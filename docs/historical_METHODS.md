# Methods and analysis decisions

## Experimental unit and scope

GSE281673 contains four pooled single-cell libraries: midgut and abdominal fat body, each at 2 and 7 days post bloodmeal. Each library contains organs pooled from seven mosquitoes. The unit of biological replication is the independently processed pool, not the individual cell or sequencing run. There is one pool per tissue-timepoint. Day, sample and processing/capture differences cannot be separated. Individuals are not longitudinally tracked. No unfed baseline is present.

Midgut is the primary biological focus. Fat body is a complementary analysis, not an independent replication of a midgut mechanism. The host count matrices do not provide per-cell viral load. The project does not analyze dengue infection, virus susceptibility or actual insecticide resistance.

## Data acquisition and recovery of author-retained cells

Unfiltered matrix/feature/barcode files are downloaded per GEO sample. Raw count matrices contain 737,280 droplet barcodes each, including empty droplets; these barcode counts are not cell counts. The deposited filtered matrices select a different set of barcodes than the final atlas.

The public author CELLxGENE API supplies cell barcodes, reference cell types, time labels and QC metrics. A read-only decoder implements the published Matrix FlatBuffer schema and validates matrix dimensions/column lengths. Sample prefixes and optional barcode `-1` suffixes are reconciled explicitly. No approximate barcode matching is allowed. Raw Matrix Market files are streamed in million-entry chunks, and only selected cells/host genes are retained, avoiding densification of the all-droplet matrix.

All 42,173 retained cells are recovered. Raw UMI totals and detected-gene counts match every atlas cell exactly; mitochondrial percentages match within 0.01 percentage points (observed differences are much smaller). Only the 19,763 host genes listed in the author atlas are retained. The extra non-host feature is excluded by identity matching to the atlas host genes, not by assuming a positional row number.

The author-selected cell set and cell labels are used as reference information. Their QC selection included mitochondrial/complexity filters and manual cluster exclusion; this project does not claim a new independent cell-calling pipeline or independently validate the reference types. Exact selection was recovered from the public atlas, rather than the author script's unavailable `cells.RDS` files. Doublets are not independently re-called; residual doublets/ambient RNA remain limitations.

## Normalization and exploratory structure

For each tissue independently:

1. Preserve original nonnegative integer host counts in `layers['counts']`.
2. Normalize each cell to 10,000 host UMIs and transform with log1p.
3. Select 2,500 highly variable genes with Scanpy's Seurat dispersion method; remove mitochondrial genes from the embedding feature set only.
4. Compute centered 30-PC PCA, 20-neighbor graph, seeded UMAP (`min_dist=0.3`, seed 42), and Leiden (`resolution=0.6`, igraph implementation, two iterations).
5. Display inherited reference labels, timepoint, independent cluster labels, descriptive marker expression and captured-cell proportions.

No day regression, CCA, Harmony or other batch integration is applied. Because day is the comparison of interest and fully confounded with library, removing day as a technical batch could also remove biology without identifying either source of variation. UMAP and clustering do not resolve that confounding. Cluster/reference concordance is descriptive on the same dataset, not external validation.

Markers are ranked using contrasts in mean log-normalized expression with ≥15% detection in the reference type. No inferential marker or temporal DEG p-values are generated. Captured-cell proportions are descriptive and compositional, not organism-level abundance estimates.

## Two-timepoint gene-expression contrasts

Require at least 30 cells from both endpoints within each reference cell type. Ten midgut and thirteen fat-body reference types are eligible (23 contrasts total). Rare/missing types are retained in composition summaries but excluded from within-type temporal contrasts.

Sum raw counts within each type/timepoint and normalize those profiles to counts per million (CPM). The primary effect is:

`log2_CPM_ratio_7_vs_2 = log2((CPM_day7 + 1) / (CPM_day2 + 1))`.

This is a pseudocount-regularized observed ratio, not a fitted negative-binomial coefficient. A gene is eligible if the maximum detection fraction is ≥0.1, combined raw counts are ≥20 and mean CPM across the two profiles is ≥10. The descriptive candidate threshold is absolute log2 ratio ≥1. Candidate counts refer to gene-by-type pairs, not necessarily unique genes.

Also report means of per-cell CP10K expression, their log2 ratio with a +1 pseudocount, detection fractions and their differences. Summed CPM profiles weight cells by their UMI totals; means of per-cell CP10K weight cells equally. The two effect magnitudes need not agree numerically.

**No time-effect p-values, FDR estimates, DESeq2 models or cell-level time tests are used.** Biological-replicate dispersion is unidentifiable. No confidence interval derived by resampling cells is presented as biological uncertainty. Lines join the two observed summaries only; no continuous trajectory, pseudotime or intermediate turning point is inferred.

## Technical sensitivity

For each eligible reference type:

- Compare effect direction under summed-CPM and equally weighted per-cell CP10K normalization.
- Draw equal numbers of cells from each endpoint without replacement, `n=min(n_day2,n_day7,500)`, 20 seeded subsamples. Report median ratios and sign agreement, not population confidence intervals.
- Restrict the count-thinning comparison to cells with ≥500 original host UMIs. Independently thin each count with probability `500 / original_total`, giving an expected 500 host UMIs per cell. This is binomial thinning, not exact rarefaction; actual resulting totals vary. Recompute CPM profile ratios after thinning. One seeded draw is used.
- Flag a candidate as technically consistent only when both normalization schemes and thinning preserve direction and ≥90% of balanced-cell subsamples agree with the primary direction.

This flag is a heuristic about these technical choices. It does not imply validated differential expression, a low false discovery rate or biological reproducibility. It cannot separate day from library effects.

## Published gene sets and annotations

Tables S7 and S12 are read from the open-access source archive. `mmc7.xlsx` provides metabolism sets grouped by `KEGG Pathway` and broad immune sets by `SubClass`. `mmc3.xlsx` provides digestion sets by `Group` and immune gene families by `Family`. Members are unique AAEL IDs; the undefined `-` category is excluded. This yields 134 source sets. Source files and per-gene memberships are retained.

Gene symbols, selected abbreviations, product descriptions and GO annotations are extracted from the published supplemental tables. Missing descriptions remain missing; human annotations or unsupported gene-name mappings are not substituted.

## Functional-program expression scores

Within each tissue, calculate each host gene's mean and population SD of log1p-CP10K expression across all retained cells. Retain set members with SD >0.01; require ≥3 such genes. A cell's set score is the mean gene z-score. Both tissues have 123 scoreable sets. Report per-type/timepoint means, medians and mean differences `day7 - day2`.

Scores summarize cohort-relative expression and depend on cell composition and normalization. They do not measure enzyme flux, TF activity or actual immune function. Absolute scores are not directly comparable between tissues standardized independently. The focused panel is explicitly recorded in `program_display_protocol.json`; all programs are included in tables/appendix plots.

A depth sensitivity reuses the same original gene means/SDs but scores log1p-CP10K expression after one seeded count-thinning draw to expected 500 UMIs per cell. Contrasts include only cells with ≥500 original UMIs and require ≥30 cells per endpoint. Both restricted-original and thinned contrasts are retained to distinguish selection from thinning. Direction agreement is descriptive; tiny contrasts can change sign without biological meaning. A secondary summary restricts original absolute score differences to ≥0.05, a display/sensitivity threshold without inferential meaning.

The midgut scores are particularly depth-sensitive. The broad peptidase score in EC-like 1 changes direction under thinning even though selected individual digestive-marker genes decrease under the gene-level checks. Therefore gene-level and program-level stories are discussed separately.

Gene-set overlap fractions summarize how many eligible member genes exceed the descriptive expression-ratio threshold in each direction. No pathway enrichment p-values are computed. TF candidates are restricted to genes with published GO:0003700 annotation; only their RNA expression changes are reported. No TF-target or binding causal claims are made.

## Reproducibility and checks

Source files have frozen hashes. Raw counts are validated for nonnegative integer values, identities and totals. Independent spot calculations recheck CPM effects, per-cell CP10K means and program score differences. Contrasts are checked for eligibility and absence of inferential p-value/FDR columns. All PNG/SVG pairs, report image embedding and Python syntax are validated. Browser checks exercise the report's selected-gene controls. Fixed random seeds support reproducibility within the pinned environment; UMAP layouts can differ across numerical-library/hardware implementations.

This is internal data/arithmetic/artifact validation, not external biological validation. A stronger experiment needs independently processed pools at each timepoint, balanced batches, additional sampling times and targeted follow-up assays.

## Additional exploratory analysis: composition versus within-reference-type change

This extension was specified after the baseline reanalysis but before its own component results were calculated. Its protocol is retained in `extension_protocol.json`. It uses reference types with at least 100 captured cells at both endpoints, with proportions renormalized within the resulting common compartment. Six midgut types cover 6,876 and 6,497 cells; eleven fat-body types cover 13,233 and 13,915 cells at days 2 and 7. Excluded populations can contribute important organ-level expression, so the common-compartment result is not automatically a whole-organ result.

For a gene, let p_kt denote a captured type fraction and mu_kt its mean linear per-cell CP10K expression. The observed difference is exactly:

`Delta = sum_k p_k7*mu_k7 - sum_k p_k2*mu_k2 = C + W`

`C = sum_k (p_k7-p_k2)*(mu_k7+mu_k2)/2`

`W = sum_k (p_k7+p_k2)*(mu_k7-mu_k2)/2`.

Both standardized endpoint profiles use midpoint proportions `(p_k2+p_k7)/2`; their difference equals W. Day-2-only and day-7-only reference weights are also checked. The accounting identity applies to linear expression, not log fold-changes. The displayed log2 ratios have a +1 pseudocount. `composition_absolute_share` is `abs(C)/(abs(C)+abs(W))`, not a causal proportion of the observed change. It is especially important not to interpret that quantity as a percent of Delta when components oppose each other.

Genes require mean observed CP10K >=0.5 and >=10% detection at either endpoint. The primary descriptive categories are: (a) direction reversal when both observed and standardized absolute log2 ratios are >=0.5 with opposite signs; (b) masked within-type change when observed absolute ratio <0.25, standardized absolute ratio >=0.5 and components oppose; (c) composition-dominated when observed absolute ratio >=0.5 and the composition absolute share is >=0.75; (d) within-type-dominated when observed absolute ratio >=0.5 and the share is <=0.25. Remaining genes are mixed/small contrasts. These are effect-based descriptions, not significance tests.

Technical depth checks use exact multivariate-hypergeometric subsampling of each eligible cell's integer host counts to exactly 500 or 1,000 UMIs. Each target includes only cells whose original host totals are at least that target, retains the same common reference types with at least 30 qualifying cells per endpoint, and uses five fixed seeds (17, 29, 43, 71, 101). Both original restricted-cell profiles and exact-depth profiles are retained. Different target depths select different cells and can change the mixture; exact molecular sampling does not remove that qualification effect. No biological confidence intervals are derived from these draws.

The strict technical reversal flag requires an original reversal, the same reversal in at least four of five draws at each target, and opposing original-observed versus within-type changes under both endpoint reference weights. No gene passes this rule. Category recurrence for selected masked/composition examples is reported transparently, without inventing an independent validation rate. For AAEL008658, depth-matched contrast estimates remain similar, but the 500-UMI gene-detection eligibility gate is not met; the result is not labeled as passing all technical criteria.

After inspecting the primary output, a secondary common-compartment sensitivity check at 1, 30 and 100 cells per endpoint was added and recorded separately in `extension_scope_sensitivity_protocol.json`. It does not alter the primary thresholds. Very sparse populations in the 1-cell scope are descriptive only.

Source-paper main-text result sections and accessible author integration scripts were inspected to distinguish this extension from reproduction. This is an additional application in the course project, not a new decomposition method or exhaustive literature novelty assessment. With one library per endpoint, the within-type component still includes library-related expression differences, and captured composition is not absolute biological abundance. Neither component has a causal interpretation.
