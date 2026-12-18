"""Report chapter distinguishing reproduction from project-specific exploration."""
from common import *

def build(img,table,section):
    audit=pd.DataFrame([
        ['Reference cell types, cell counts, major digestive/immune markers','Reproduction / secondary reanalysis','Already presented by the source paper; reference identities are inherited.'],
        ['Day-2/day-7 gene and program views','Secondary reanalysis','A systematic project view of source data, not a claim of a new biological observation.'],
        ['Capture-depth checks, balanced-cell resampling','Project-specific robustness audit','Additional technical scrutiny; it cannot create biological replication.'],
        ['Exact composition-versus-within-type decomposition','New exploratory application in this project','Quantifies two sources of an aggregate contrast; not a new statistical method.'],
        ['Composition-masked candidates and repeated exact UMI matching','New exploratory candidate prioritization','Hypothesis generation only; no first-in-literature or externally validated discovery claim.']],
        columns=['Analysis','Contribution level','Interpretation'])
    intro=section('What reproduces the paper, and what is added here?',
        '<p>The baseline report was primarily a reproduction and secondary reanalysis. '
        'For example, the source paper already described expansion of GAM1 expression into additional midgut clusters '
        'at day 7. Replotting that pattern does not make it our discovery. We have now added a separate quantitative '
        'question: <strong>how much of an aggregate expression contrast is associated with captured-cell composition, '
        'and how much with expression differences within the same reference types?</strong></p>'
        +'<style>.contribution-table .data{display:table;table-layout:fixed;white-space:normal;width:100%}.contribution-table th,.contribution-table td{vertical-align:top;overflow-wrap:anywhere}</style><div class="contribution-table">'
        +table(audit)+'</div>'+
        '<p>The novelty assessment compares the source main-text Results/Methods and the accessible author integration '
        'scripts. We did not find this explicit component decomposition there. This is a project-specific extension '
        'relative to the analysis inspected, not an exhaustive literature novelty claim. '
        '<a href="https://doi.org/10.1016/j.xgen.2025.100924">Source paper</a>; '
        '<a href="https://gitlab.pasteur.fr/hlopezma/aedescellatlas">author scripts</a>.</p>')
    summary=pd.read_csv(TABLES/'extension_summary.csv')
    cover=pd.read_csv(TABLES/'extension_scope_coverage.csv')
    maincover=cover[cover.scope.eq('original common compartment')][['tissue','day','included_cells','all_author_cells','retained_fraction']]
    fat=pd.read_csv(TABLES/'fatbody_composition_state_decomposition.csv.gz').fillna('')
    mid=pd.read_csv(TABLES/'midgut_composition_state_decomposition.csv.gz').fillna('')
    f=fat.set_index('gene_id').loc['AAEL008658'];masked=fat.set_index('gene_id').loc['AAEL023187']
    mt=mid[mid.gene_id.isin(['AAEL012340','AAEL002360','AAEL004522'])]
    # Separate gene scales keep the small GAM1 components visible next to CHYM.
    fig,axes=plt.subplots(3,2,figsize=(12,8))
    for row,(gene,label) in enumerate([('AAEL012340','Lipase 1'),('AAEL002360','CHYM'),('AAEL004522','GAM1')]):
        r=mid.set_index('gene_id').loc[gene]
        values=[[r.composition_component,r.within_type_component],
                [r.median_composition_component_at_500,r.median_within_type_component_at_500]]
        lo=min(0,*values[0],*values[1]);hi=max(0,*values[0],*values[1]);span=max(hi-lo,.01)
        for col in [0,1]:
            ax=axes[row,col]
            labels=[f'Composition ({values[col][0]:.3f})',f'Within type ({values[col][1]:.3f})']
            ax.barh(labels,values[col],color=['#D7833D','#187F89'])
            ax.axvline(0,color='#738883',lw=.7);ax.set_xlim(lo-.08*span,hi+.2*span)
            ax.set_title(label+(' · original' if col==0 else ' · median exact 500 UMIs'),fontsize=10)
            if row==2:ax.set_xlabel('Signed contribution to mean change (CP10K)')
    fig.suptitle('Common midgut compartment · composition and within-type components')
    fig.tight_layout();savefig('midgut_extension_prior_gene_components')
    scope=pd.read_csv(TABLES/'extension_scope_sensitivity_all_genes.csv.gz')
    scopeview=scope[scope.tissue.eq('fatbody')&scope.gene_id.isin(['AAEL008658','AAEL023187'])][[
        'min_cells','gene_id','observed_log2_ratio','standardized_log2_ratio']]
    draws=pd.read_csv(TABLES/'extension_exact_depth_draws.csv.gz')
    detail=[]
    for tissue,gene,label in [('midgut','AAEL000549','Fibulin annotation: scope/depth-sensitive'),
                              ('fatbody','AAEL008658','Leucine-rich immune protein'),
                              ('fatbody','AAEL023187','Uncharacterized masked candidate')]:
        b=mid if tissue=='midgut' else fat;r=b.set_index('gene_id').loc[gene]
        d=draws[draws.tissue.eq(tissue)&draws.gene_id.eq(gene)]
        for target in [500,1000]:
            q=d[d.target==target]
            detail.append(dict(tissue=tissue,gene_id=gene,target_UMIs=target,description=label,
                median_observed_log2_ratio=q.observed_log2_ratio.median(),
                median_fixed_composition_log2_ratio=q.standardized_log2_ratio.median(),
                draws_preserving_original_category=int(q.category.eq(r.category).sum()),total_draws=len(q)))
    recurrence=pd.DataFrame(detail);recurrence.to_csv(TABLES/'extension_selected_candidate_recurrence.csv',index=False)
    body=(
        '<p><strong>New question:</strong> an organ-level gene can appear higher because the captured mixture '
        'contains more of a cell type that already expresses it strongly. Conversely, a within-type decrease '
        'can be masked by a rising fraction of that type. We quantify this distinction rather than treating '
        'all aggregate differences as a cell-intrinsic response.</p>'
        '<h3>Design fixed before this extension was computed</h3>'
        '<p>The primary analysis retains reference types with at least 100 cells at both endpoints: '
        'six midgut and eleven fat-body types. Proportions are renormalized within each common compartment. '
        'The result therefore concerns that retained compartment, not every cell in an intact organ. '
        'A secondary, explicitly post-analysis scope audit includes thresholds of 30 and 1 cell per endpoint; '
        'these checks do not redefine the primary discovery thresholds.</p>'+table(maincover)+
        '<p>For each gene, write the observed mean as Σ p<sub>k,t</sub> μ<sub>k,t</sub>, where p is the '
        'captured reference-type fraction and μ is its mean linear CP10K expression. The exact symmetric identity is:</p>'
        '<pre>Observed difference = captured-composition component + within-reference-type component\n'
        'C = Σ (p7 − p2) × (μ7 + μ2) / 2\n'
        'W = Σ (p7 + p2) × (μ7 − μ2) / 2</pre>'
        '<p>Fixing both endpoints to midpoint proportions gives a standardized expression difference equal to W. '
        'The accounting is performed on linear expression; displayed log2 ratios use a +1 pseudocount and are '
        'not themselves additively decomposed. The names of the components describe accounting associations, '
        'not causal effects of changing cell abundance or expression.</p>'
        '<h3>Result 1: the familiar digestive-marker changes are quantified, not relabeled as discoveries</h3>'
        +img('midgut_extension_prior_gene_components','Original and median exact-500-UMI components for the three previously illustrated genes, within the common midgut compartment.')
        +table(mt[['gene_id','observed_delta','composition_component','within_type_component','composition_absolute_share']])+
        '<p>The lipase-1 and CHYM declines are predominantly within-reference-type in this accounting. '
        'For GAM1, the composition component opposes rather than explains the within-type increase in this '
        'restricted compartment. These quantify the baseline observations; they are not new gene discoveries. '
        'Rare cardia cells are excluded from the primary six-type compartment, so no whole-midgut attribution '
        'is claimed for GAM1.</p>'
        '<h3>Result 2: an immune-associated aggregate increase is largely a captured-mixture signal</h3>'
        f'<p><strong>AAEL008658</strong>, annotated in the source tables as a leucine-rich immune protein, '
        f'has an observed mean of {f.observed_mean_day2:.3f} → {f.observed_mean_day7:.3f} CP10K in the '
        f'common fat-body compartment. Its pseudocount-regularized observed log2 ratio is '
        f'{f.observed_log2_ratio:.3f}, but becomes {f.standardized_log2_ratio:.3f} under fixed composition. '
        f'The signed components are C={f.composition_component:.3f}, W={f.within_type_component:.3f} CP10K; '
        f'composition contributes about {100*f.composition_absolute_share:.1f}% of the combined absolute component magnitude '
        '(both components are positive in this example).</p>'
        +img('extension_immune_gene_contributors','The largest positive composition contribution comes from the increased captured granulocyte fraction, not a measured increase in organism-level granulocyte abundance.')+
        '<p>This supports a focused follow-up question: <em>does an apparent organ-level immune signature '
        'mainly reflect a different captured granulocyte mixture rather than uniform activation of fat-body cells?</em> '
        'The aggregate-versus-standardized gap is similar across exact-500 and exact-1,000-UMI median profiles '
        'and across the three compartment definitions. However, the strict original category does not pass '
        'the rarefied ≥10%-detection gate in the 500-UMI draws. It is therefore a quantitatively consistent '
        'illustration, not a gene that passes every technical eligibility criterion, and no immune-function '
        'or causal activation claim is made.</p>'
        '<h3>Result 3: a provisional expression change can be masked by composition</h3>'
        f'<p><strong>AAEL023187</strong> has no informative product description in the extracted source tables. '
        f'Its aggregate log2 ratio is {masked.observed_log2_ratio:.3f}, compared with '
        f'{masked.standardized_log2_ratio:.3f} at fixed composition. The positive composition component '
        f'({masked.composition_component:.3f}) partially offsets a negative within-type component '
        f'({masked.within_type_component:.3f}) CP10K. This meets the primary masked-change definition and '
        'recurs in four of five draws at each exact depth target. It remains an uncharacterized '
        'candidate requiring annotation and independent experiments.</p>'
        +img('extension_selected_examples_depth','Post-analysis illustrative examples. The midgut fibulin example changes interpretation at the deeper target; fat-body examples have more consistent observed-versus-standardized contrasts. Target-specific subsets differ.')
        +table(recurrence)+
        '<h3>Negative and sensitivity results are retained</h3>'+table(summary)+
        '<p><strong>No gene meets the strict direction-reversal rule</strong> in the primary compartments. '
        'We retain that negative result rather than lower the threshold to manufacture a Simpson-like example. '
        'The midgut fibulin candidate is not stable across depth-qualified subsets and is not promoted as '
        'a robust finding. Technical recurrence is not a probability of biological reproducibility.</p>'
        '<details><summary>Secondary compartment-definition audit for the fat-body examples</summary>'
        +table(scopeview)+
        '<p>The 1-cell scope can contain extremely sparse reference populations and is a sensitivity analysis '
        'only. A stable result across these scopes is still conditional on the captured libraries.</p></details>'
        '<details><summary>All-gene component maps</summary>'
        +img('midgut_extension_component_map','Eligible genes in the primary common midgut compartment; signed accounting components.')
        +img('fatbody_extension_component_map','Eligible genes in the primary common fat-body compartment; no time-effect p-values.')+'</details>'
        '<h3>How this extends the original paper</h3>'
        '<p>The extension turns a descriptive cell atlas into a composition-standardization question, adds '
        'an exact component accounting, screens for masked/reversed aggregate interpretations, repeats '
        'exact per-cell molecule subsampling at two depths, and exposes dependence on the compartment definition. '
        'This is a new exploratory analysis in this course project. The statistical identity is established '
        'algebra, the data and labels come from the original study, and the candidates are not experimentally '
        'validated or claimed to be first in the literature.</p>'
        '<p>Next validation: independently processed pools at both times, matched cell-type measurements '
        'of AAEL008658 and AAEL023187, and an independent measure of granulocyte abundance/capture. '
        'No causal attribution can be recovered from the current unreplicated libraries alone.</p>')
    return intro,section('New exploration: captured composition versus within-type expression',body)
