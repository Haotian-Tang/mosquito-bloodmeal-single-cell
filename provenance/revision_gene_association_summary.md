# Same-Day-7 immune/cuticle association sensitivity

Does pooling the observed Day-7 profiles amplify immune/cuticle anticorrelation compared with associations within or conditional on profile labels?

| Pair | Pooled | Within G1 | Within G2 | Profile-adjusted |
|---|---:|---:|---:|---:|
| NimB2 / Cuticle AAEL015163 | -0.396 | -0.088 | -0.002 | -0.053 |
| NimB2 / CPLCA3 | -0.392 | -0.062 | -0.033 | -0.037 |
| LRIM16 / Cuticle AAEL015163 | -0.198 | -0.031 | +0.092 | +0.022 |
| LRIM16 / CPLCA3 | -0.196 | +0.003 | +0.057 | +0.031 |

- All four pooled Day-7 coefficients are negative; within-profile coefficients and profile-adjusted rank coefficients are much closer to zero.
- This is consistent with between-profile mixing contributing to the pooled pattern, not proof of a cell-intrinsic regulatory tradeoff.
- No percentage of correlation explained is calculated. Conditional correlations do not add to a pooled Spearman coefficient.
- The expression profiles and Gra-Cut-like pattern were already described in the source study; the contribution here is association sensitivity, not profile discovery.
- Leaving the four tested genes out of graph features still attenuates the pooled negative associations, but conditional coefficients are more negative than with the original labels. The attenuation magnitude depends on the data-derived partition; associations cannot generally be described as vanishing.

## Feature-exclusion sensitivity

{
  "status": "complete",
  "genes_excluded": [
    "AAEL019650",
    "AAEL008658",
    "AAEL015163",
    "AAEL001704"
  ],
  "genes_that_were_original_HVGs": [
    "AAEL019650",
    "AAEL008658",
    "AAEL015163",
    "AAEL001704"
  ],
  "HVG_count_after_exclusion": 1491,
  "all_cell_ARI_to_original": 0.8503133791491119,
  "Day7_ARI_to_original": 0.7173063363685547,
  "all_cell_cluster_counts": {
    "1": 1647,
    "0": 1129,
    "2": 907
  },
  "Day7_cluster_counts": {
    "1": 1647,
    "2": 907
  },
  "day_by_cluster": {
    "2": {
      "0": 1129,
      "1": 0,
      "2": 0
    },
    "7": {
      "0": 0,
      "1": 1647,
      "2": 907
    }
  },
  "labels_inferred_from_same_data": true,
  "interpretation": "Direct tested-gene feature exclusion, not independent biological validation"
}

Limitations: Ranks contain many ties from zero counts. CP10K fractions share a denominator and can create compositional dependence. Profile labels are inferred from the same expression data; conditioning can remove genuine between-profile biology and is circular as regulatory validation. Leaving four genes out reduces direct feature reuse but does not make the profile labels independent, because other genes remain correlated. A weaker conditional coefficient is not a percent of correlation explained, causal mediation, or evidence of no regulation. The source of RNA can include biological expression, ambient RNA, co-isolation, or unresolved cell identity.
