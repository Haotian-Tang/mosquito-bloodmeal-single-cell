# What is reproduced, and what is our additional exploration?

## Honest contribution statement

The original project report primarily reproduced/reanalyzed the public single-cell atlas. Cell identities, major population patterns and many digestive/immune markers were already reported by Vial et al. (2025). In particular, later expansion of GAM1 expression into additional midgut clusters is in the source paper. It is not our new discovery.

Our additional question is:

> Does an aggregate expression difference come from a changed captured-cell mixture, or from expression differences within the same reference cell types?

The paper shows both cell populations and expression profiles, but we did not find this explicit component accounting in the inspected main-text Results/Methods or accessible integration scripts. This is a project-specific extension relative to that material. We have not performed an exhaustive literature novelty search, and the algebra is not a new statistical method.

## Why the question matters

A gene concentrated in one reference type can appear higher in an organ-level profile simply because more cells of that type were captured. Conversely, an increasing captured fraction can conceal declining expression inside a type. Neither pattern can be understood from a pooled gene fold-change alone.

We therefore fix a common cell compartment, compare observed and composition-standardized profiles, and decompose their linear expression differences exactly. We preserve signed components because opposing contributions can cancel. This is accounting of associations; it is not causal mediation or proof of cell-intrinsic regulation.

## Additional work actually performed

1. Fixed the main common compartment at reference types with at least 100 cells at both endpoints: six midgut and eleven fat-body types.
2. Applied an exact symmetric decomposition of linear CP10K mean expression into captured-composition and within-reference-type components.
3. Screened for composition-dominated, within-type-dominated, masked and direction-reversal patterns using written effect/eligibility rules.
4. Matched molecules exactly within cells at 500 and 1,000 UMIs, five fixed random seeds per target, after explicitly qualifying cells for each depth.
5. Kept a secondary audit of common-compartment definitions at 1, 30 and 100 cells per endpoint. This was added after the initial decomposition, is labeled secondary, and does not redefine the main thresholds.
6. Retained negative and unstable outcomes instead of relaxing thresholds to produce attractive examples.

## Exploratory findings and their limits

### An immune-associated aggregate increase is largely mixture-associated

AAEL008658 is annotated in the source tables as a leucine-rich immune protein. In the primary common fat-body compartment its observed mean increases from 0.837 to 1.945 CP10K. The +1-pseudocount log2 contrast shrinks from 0.681 to 0.159 when both endpoints use the same cell composition.

The original signed decomposition is C=0.847 and W=0.261 CP10K. The largest positive composition contribution comes from the captured granulocyte fraction. The observed-versus-standardized contrast remains similar in the median exact-depth profiles and across common-compartment cutoffs. However, the gene does not meet the rarefied ≥10%-detection eligibility rule in the 500-UMI draws, so it is not described as passing every technical gate.

This suggests a follow-up question about mixture-associated immune signatures. It does not establish actual immune activation or organism-level granulocyte expansion, because capture and processing may also change the observed mixture.

### A provisional masked-change candidate

AAEL023187 has no informative product annotation in the extracted tables. Its observed +1-pseudocount log2 ratio is -0.241 versus -0.635 at fixed composition. A positive composition contribution partly offsets a negative within-type contribution. It meets the masked-change criterion in four of five draws at each exact depth target. It is a candidate for annotation and replicated follow-up, not a confirmed new gene mechanism.

### Negative and sensitivity results

- No gene meets the strict primary direction-reversal rule; this negative result is preserved.
- The midgut fibulin annotation AAEL000549 is an attractive masking example in the original profiles, but its interpretation changes in the depth-qualified subsets. It is not promoted as robust.
- Previously illustrated lipase/CHYM declines are predominantly within-reference-type in this accounting. This quantifies a known pattern rather than renaming it a discovery.
- Primary midgut conclusions are restricted to the common six-type compartment; rare cardia cells are excluded. A whole-midgut GAM1 attribution would require the separate sparse-population sensitivity analysis and stronger data.

## What we can honestly claim

We added a transparent, reproducible composition-standardization analysis and generated a small set of testable exploratory hypotheses, while identifying depth/scope-sensitive interpretations. We cannot claim a new statistical method, first-in-literature gene discovery, causal temporal mechanism or independent experimental validation.

Next experiments should use independent pools at each time, balance processing batches, measure matched cell populations, and validate candidate expression and abundance separately.

Source: [Vial et al., Cell Genomics (2025)](https://doi.org/10.1016/j.xgen.2025.100924); [public author scripts](https://gitlab.pasteur.fr/hlopezma/aedescellatlas). See `extension_protocol.json`, full result tables and `EXTENSION_VALIDATION.json` for the performed analysis.
