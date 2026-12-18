# Revised expression landscape

Are day-associated digestive and immune expression changes shared across reference cell types or gene/cell-type dependent, after distinguishing composition from within-type contrasts?

The conventional MA display adds whole-transcriptome context without fabricating a significance axis. The cell-type heatmap and detection dotplot show that selected digestive/immune effects are not uniform across genes and populations.

- midgut / Enterocyte_like_1: 12,050 detected genes, 1,805 eligible; 270 direction-checked effects higher on day2 and 44 higher on day7.
- fatbody / Trophocyte_2: 14,092 detected genes, 4,094 eligible; 511 direction-checked effects higher on day2 and 219 higher on day7.
- fatbody / Hemocyte_Granulocyte: 14,319 detected genes, 4,800 eligible; 229 direction-checked effects higher on day2 and 247 higher on day7.

## Interpretation

- Lipase1 and CHYM decline and GAM1 rises across the three displayed enterocyte references; these are known markers, now placed in a whole-transcriptome and cross-type context.
- In displayed trophocytes and granulocytes, lysozyme and SRPN20 decline while VLG-1 rises. Thus an aggregate immune-associated increase is not equivalent to uniform induction of immune-set genes.
- NimB2/LRIM16 expression is concentrated in hemocyte references, while VLG-1/lysozyme also occur in trophocytes; captured mixture and within-type effects must be interpreted separately.
- The MA displays use all detected genes and label only a purposeful annotated panel. Colored points represent effect/technical criteria, not significant DEGs.
- Within-type day contrasts still contain library and unresolved-state effects; causal time, immune activity, or antiviral mechanism cannot be inferred.

## Plot choice

Use the MA/effect landscape instead of a volcano significance axis, because no replicated time-effect p values are available. A synthetic or cell-pseudoreplicate significance axis would misrepresent the experimental unit.

Primary sources: https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html; https://pmc.ncbi.nlm.nih.gov/articles/PMC7854630/; https://doi.org/10.1016/j.xgen.2025.100924
