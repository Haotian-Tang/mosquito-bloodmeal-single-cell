"""Build a portable, illustrated report and a reproducible project walkthrough."""
from common import *
import base64,html,textwrap,importlib.metadata,sys,struct

design=json.loads((TABLES/'design_audit.json').read_text())
audit=pd.read_csv(TABLES/'input_reconciliation.csv')
elig=pd.read_csv(TABLES/'contrast_eligibility.csv')
sens=pd.read_csv(TABLES/'temporal_sensitivity_summary.csv')
programs=pd.read_csv(TABLES/'temporal_program_scores.csv')
program_sensitivity=pd.read_csv(TABLES/'temporal_program_sensitivity.csv')
coverage=pd.read_csv(TABLES/'gene_set_coverage.csv')
genes=pd.read_csv(TABLES/'top_temporal_candidates.csv').fillna('')
regs=pd.read_csv(TABLES/'candidate_transcription_factors.csv').fillna('')
explore=json.loads((TABLES/'exploration_summary.json').read_text())

# A transparent, post-analysis biological illustration; not a prespecified test.
effect=pd.read_csv(TABLES/'midgut_all_temporal_effects.csv.gz').fillna('')
story=effect[effect.cell_type.eq('Enterocyte_like_1')&effect.gene_id.isin(['AAEL012340','AAEL002360','AAEL004522'])].copy()
story['name']=story.gene_id.map({'AAEL012340':'Lipase 1','AAEL002360':'CHYM / endopeptidase','AAEL004522':'Gambicin / GAM1'})
story=story.set_index('gene_id').loc[['AAEL012340','AAEL002360','AAEL004522']].reset_index()
story.to_csv(TABLES/'illustrative_EC_like1_gene_changes.csv',index=False)
fig,axes=plt.subplots(1,3,figsize=(11,3.5))
for ax,(_,r) in zip(axes,story.iterrows()):
    values=[r.mean_CP10K_day2,r.mean_CP10K_day7]
    ax.plot([2,7],values,lw=1.5,color='#607276')
    ax.scatter([2,7],values,c=[DAY_COLORS['2dpbm'],DAY_COLORS['7dpbm']],s=60,zorder=3)
    for x,y in zip([2,7],values):ax.annotate(f'{y:.2f}',(x,y),xytext=(0,9),textcoords='offset points',ha='center',fontsize=8)
    ax.set(xticks=[2,7],xlabel='Day after bloodmeal',ylabel='Mean normalized expression (CP10K)',title=r['name'])
    ax.set_ylim(0,max(values)*1.3)
fig.suptitle('EC-like 1: selected digestive and antimicrobial gene contrasts',y=1.04)
fig.tight_layout();savefig('main_three_gene_story')

focus=json.loads((TABLES/'program_display_protocol.json').read_text())['focus']
depth_summary=[]
for tissue in ['midgut','fatbody']:
    d=program_sensitivity[program_sensitivity.tissue.eq(tissue)].copy()
    use=d[d.thinned_delta.notna()]
    material=use[use.original_delta.abs()>=.05]
    depth_summary.append(dict(tissue=tissue,program_type_pairs=len(use),sign_agreement_all=use.direction_agreement.mean(),
        pairs_with_abs_original_delta_ge_005=len(material),sign_agreement_abs_delta_ge_005=material.direction_agreement.mean()))
    p=d[d.program.isin(focus)].pivot(index='program',columns='cell_type',values='thinned_delta').reindex(focus).dropna(how='all')
    p=p.rename(index=lambda s:s.split(' | ')[1].replace('_',' '),columns=short)
    fig,ax=plt.subplots(figsize=(12,6.5));vmax=max(.1,np.nanquantile(np.abs(p.to_numpy()),.95))
    sns.heatmap(p,ax=ax,cmap='vlag',center=0,vmin=-vmax,vmax=vmax,cbar_kws={'label':'Day 7 − day 2 score after count thinning'})
    ax.set(title=tissue.title()+' · depth-matched program sensitivity (one seeded thinning draw)',xlabel='',ylabel='')
    savefig(tissue+'_temporal_program_thinned_heatmap')
pd.DataFrame(depth_summary).to_csv(TABLES/'program_depth_sensitivity_summary.csv',index=False)
depth_ec=program_sensitivity[program_sensitivity.tissue.eq('midgut')&program_sensitivity.cell_type.eq('Enterocyte_like_1')&program_sensitivity.program.isin(focus)]
show=depth_ec[['program','original_delta','restricted_original_delta','thinned_delta']].set_index('program')
show.index=[x.split(' | ')[1].replace('_',' ') for x in show.index]
fig,ax=plt.subplots(figsize=(9,8));show[['original_delta','thinned_delta']].plot.barh(ax=ax,color=['#D99D6B','#187F89'])
ax.axvline(0,color='#526864',lw=.7);ax.set(title='EC-like 1 · program contrast sensitivity to capture depth',xlabel='Observed score difference (day 7 − day 2)',ylabel='')
ax.legend(['Original normalized counts','Count-thinned sensitivity'],frameon=False,fontsize=8)
savefig('midgut_program_depth_sensitivity')

def img(name,caption):
    p=FIGURES/(name+'.png');raw=p.read_bytes();data=base64.b64encode(raw).decode()
    width,height=struct.unpack('>II',raw[16:24])
    return f'<figure><img loading="lazy" width="{width}" height="{height}" alt="{html.escape(caption)}" src="data:image/png;base64,{data}"><figcaption>{html.escape(caption)}</figcaption></figure>'
def table(df,cols=None):
    return df.to_html(index=False,columns=cols,escape=True,float_format=lambda x:f'{x:.3g}',border=0,classes='data')
def section(title,content):return f'<section><h2>{html.escape(title)}</h2>{content}</section>'

sampletable=audit[['sample_id','tissue','day','retained_cells','features','max_author_UMI_difference','max_author_gene_difference']].copy()
neligible=int(elig.eligible.sum());nall=len(elig)
sumtable=sens.groupby('tissue').agg(eligible_contrasts=('cell_type','size'),gene_type_pairs=('eligible_genes','sum'),
                                  effect_candidates=('candidates','sum'),technically_consistent=('technically_consistent_candidates','sum')).reset_index()
storyview=story[['name','gene_id','mean_CP10K_day2','mean_CP10K_day7','log2_CPM_ratio_7_vs_2','balanced_cell_sign_agreement']]
rare=elig[~elig.eligible]
foc=programs[programs.tissue.eq('midgut')&programs.cell_type.eq('Enterocyte_like_1')&programs.program.str.startswith(('Digestion','Immunity'))]

content=[]
content.append(section('1. The question and the study design',
    '<p>After a bloodmeal, how do mosquito cells redistribute their digestive, metabolic and immune expression programs? '
    'The primary analysis examines the midgut; the fat body is a complementary tissue analysis.</p>'
    '<p>The source is Vial et al., <em>Cell Genomics</em> (2025), '
    '<a href="https://doi.org/10.1016/j.xgen.2025.100924">doi:10.1016/j.xgen.2025.100924</a>, '
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673">GSE281673</a>. '
    'Each tissue–timepoint library pools seven mosquito organs. There is one pooled library per combination, '
    'not seven independently measured mosquitoes. This is a day-2/day-7 comparison after blood feeding, '
    'not a blood-fed/unfed experiment, a repeated-measures study, or a controlled dengue infection experiment.</p>'
    +table(sampletable)+img('01_retained_cells','Author-retained cell counts. Cell counts are not biological replicate counts.')+
    '<div class="notice">What can be estimated: observed expression contrasts in these libraries. '
    'What cannot be estimated: biological-replicate variance, a general population time effect, continuous kinetics, '
    'causal effects of blood feeding, or a turning point between days 2 and 7.</div>'))
content.append(section('2. Reconstructing the analysis inputs',
    '<p>All four unfiltered integer count matrices were downloaded from GEO. Public CELL×GENE annotations '
    'provided the author-retained barcodes and cell types. Those barcodes were matched exactly to the raw matrices; '
    'all 42,173 retained cells were recovered. Recomputed host UMI totals and detected-gene counts matched '
    'the atlas exactly for every cell; mitochondrial percentages matched within numerical rounding.</p>'
    '<p>The GEO filtered matrices contain a different barcode selection (15,270 / 19,004 midgut; '
    '2,051 / 453 fat body), so they were not used as the final cell set. The author whitelist was recovered '
    'from the atlas API instead of guessing it from the file name. Only the 19,763 host genes listed in '
    'the atlas enter downstream analysis. No FASTQ alignment was repeated.</p>'
    '<p>Original atlas labels and published quality selection are retained as reference information. '
    'This is an author-selected-cell reanalysis with independently recomputed expression and embeddings; '
    'it is not a de novo cell-calling or independent validation study.</p>'
    +img('midgut_qc_metrics','Midgut quality metrics after published cell selection. Sequencing/capture depth differs between libraries.')
    +img('fatbody_qc_metrics','Fat-body quality metrics after published cell selection.')+
    '<p>References: <a href="https://aedes-cell-atlas.pasteur.cloud/">Aedes Cell Atlas</a>; '
    '<a href="https://gitlab.pasteur.fr/hlopezma/aedescellatlas">public author R scripts</a>. '
    'The code record linked by the article on Zenodo is restricted; the public GitLab scripts were located separately.</p>'))
for tissue in ['midgut','fatbody']:
    ex=next(x for x in explore if x['tissue']==tissue)
    content.append(section(('3. Midgut cell landscape' if tissue=='midgut' else '4. Complementary fat-body landscape'),
        f'<p>{ex["cells"]:,} cells; {ex["reference_types"]} author reference types; '
        f'{ex["leiden_clusters"]} independently computed Leiden clusters. The uncorrected embedding uses '
        'CP10K normalization, log1p, 2,500 highly variable genes with mitochondrial genes excluded from '
        'the embedding feature set, 30 PCs, 20 neighbors and seeded UMAP. No expression imputation or '
        'day-based batch integration was used: day and library are confounded and cannot be separated.</p>'
        +img(tissue+'_umap_author_cell_type',tissue.title()+' UMAP with inherited author reference cell types.')
        +img(tissue+'_umap_timepoint',tissue.title()+' UMAP by day. Separation can reflect both biology and library effects.')
        +img(tissue+'_composition','Observed captured-cell composition, not organism-level abundance or cell proliferation.')
        +f'<details><summary>Independent clustering and reference-marker diagnostics</summary>'
        f'<p>Adjusted Rand index with reference types: {ex["cluster_reference_ARI"]:.3f}. '
        'This is a descriptive concordance measure on the same cells, not external validation. '
        'Author labels were obtained using a different integrated workflow.</p>'
        +img(tissue+'_umap_independent_leiden','Independent unintegrated Leiden labels.')
        +img(tissue+'_cluster_reference_overlap','Within-cluster fractions assigned to each author reference type.')
        +img(tissue+'_marker_heatmap','Descriptive reference markers selected from the same data; no time-effect p-values.')+'</details>'))
content.append(section('5. Gene expression changes between the two observed times',
    '<p>For each author cell type with at least 30 retained cells at each timepoint, integer counts were '
    'summed within the library and converted to CPM. The primary contrast is '
    '<code>log2((CPM_day7 + 1)/(CPM_day2 + 1))</code>. These sums are descriptive expression profiles, '
    'not independent pseudobulk replicates for DESeq2. Genes require at least 10% detection in either '
    'timepoint, at least 20 combined raw counts and mean CPM ≥10. An absolute log2 ratio ≥1 marks '
    'an effect-size candidate; it is not an FDR-significant DEG. The broad peptidase program '
    'is depth-sensitive even when some individual marker genes show technically consistent changes.</p>'
    f'<p>{neligible} of {nall} reference types meet the cell-count eligibility rule. '
    'Counts below are gene-by-cell-type pairs; the same gene can occur in multiple types.</p>'
    +table(sumtable)+img('main_three_gene_story','Three post-analysis illustrative genes in the author EC-like 1 population. Segments join two measurements; they are not fitted trajectories.')
    +'<p>In EC-like 1 cells, selected protein/lipid digestion markers decline while gambicin, an antimicrobial '
    'peptide gene, is higher in the later library. This motivates a hypothesis of changing functional priorities; '
    'it does not establish an organism-wide switch from digestion to immunity, and it is not a novel independent '
    'validation of the source paper.</p>'+table(storyview)+
    '<p>CP10K means average equally weighted per-cell normalized expression. CPM ratios instead use summed '
    'library counts and therefore weight high-UMI cells more heavily. Their numerical magnitudes need not match.</p>'
    +img('midgut_two_timepoint_gene_profiles','Selected high-effect genes in the best represented eligible midgut reference type; selection is descriptive.')
    +'<details><summary>Fat-body gene profiles and pooled MA diagnostics</summary>'
    +img('fatbody_two_timepoint_gene_profiles','Selected fat-body gene profiles.')
    +img('midgut_pooled_MA','Whole-midgut observed changes mix within-cell-type effects and captured-cell composition changes.')
    +img('fatbody_pooled_MA','Whole-fat-body observed changes; no inferential p-values.')+'</details>'+
    '<details><summary>Types excluded from temporal gene comparisons</summary>'+table(rare)+'</details>'))
content.append(section('6. Digestive, metabolic and immune expression programs',
    '<p>Published mosquito gene sets were extracted from Tables S7 and S12 (134 defined sets). '
    'Metabolic sets follow KEGG pathway labels; immune sets use broad subclasses and gene families; '
    'digestive sets use published functional groups. A set is scored if at least three genes have nonzero '
    'expression variability. In each tissue, log1p-CP10K expression is standardized per gene across all '
    'retained cells and averaged across the set. A score is a cohort-relative expression summary, '
    'not measured biochemical flux or direct pathway activity; its absolute magnitude is not comparable '
    'between independently standardized tissues.</p>'
    '<p>Displayed differences are the day-7 minus day-2 means within each reference cell type. '
    'The heatmap shows a fixed biologically motivated panel; all computed programs and coverage '
    'are included in the tables. Color limits clip the most extreme displayed differences for readability.</p>'
    +'<div class="notice">Important sensitivity result: program contrasts are strongly affected by capture depth in the midgut. '
    'Among program–type pairs with absolute original score difference ≥0.05, only '
    f'{depth_summary[0]["sign_agreement_abs_delta_ge_005"]:.1%} preserve direction after a single depth-matched thinning draw. '
    'This is a technical diagnostic, not a validated reliability probability. Interpret the original heatmap together with the sensitivity view.</div>'
    +img('midgut_temporal_program_heatmap','Original normalized within-type program contrasts in the midgut; depth-sensitive.')
    +img('midgut_temporal_program_thinned_heatmap','Count-thinned sensitivity, restricted to cells with ≥500 original UMIs; expected 500 UMIs per cell. Separate color limits are used.')
    +img('midgut_program_depth_sensitivity','Original and count-thinned contrasts in EC-like 1. The broad peptidase contrast changes sign; individual gene behavior is not equivalent to a program-wide change.')
    +img('midgut_two_timepoint_program_profiles','Largest contrasts among the displayed program panel, selected after analysis. No confidence intervals from biological replicates are available.')
    +'<details><summary>EC-like 1 program summaries</summary>'+table(foc[['program','mean_day2','mean_day7','delta_7_minus_2']])+'</details>'
    +img('fatbody_temporal_program_heatmap','Complementary within-type program contrasts in the fat body.')+
    '<p>Gene-set candidate overlap fractions are also supplied as descriptive summaries. '
    'No enrichment p-values or pathway-level population claims are generated.</p>'
    +'<details><summary>Fat-body program depth sensitivity and summary</summary>'
    +img('fatbody_temporal_program_thinned_heatmap','Fat-body count-thinned program contrasts. No biological-replicate inference.')
    +table(pd.DataFrame(depth_summary))+'</details>'))
content.append(section('7. Technical sensitivity and candidate regulation',
    '<p>Three sensitivity checks address technical choices: (1) compare CPM contrast directions with ratios '
    'of per-cell mean CP10K; (2) repeat equal-cell-count subsampling 20 times '
    '(up to 500 cells per group, seed 42); (3) restrict to cells with at least 500 host UMIs and '
    'binomially thin counts to an expected 500 UMIs per cell. A technical-consistency flag requires '
    'the same effect direction under both normalization schemes and thinning, and at least 90% '
    'sign agreement across balanced-cell subsamples. This is a heuristic stability flag, not '
    'biological replication, an FDR estimate or a confidence interval. It cannot remove sample–day confounding.</p>'
    +table(sens[['tissue','cell_type','n_day2','n_day7','eligible_genes','candidates','technically_consistent_candidates','normalization_spearman']])+
    '<p>Transcription-factor candidates are restricted to published mosquito genes carrying GO:0003700 '
    '(DNA-binding transcription factor activity). Their expression contrasts are supplied for hypothesis '
    'generation. No human TF-target sets were transferred to mosquitoes, and no TF activity, binding '
    'or regulatory causality is inferred from TF RNA expression alone.</p>'))
content.append(section('8. Explore selected gene profiles',
    '<p>This small explorer contains the top technically consistent effect candidates per eligible cell type '
    'and direction, plus the three illustrative genes. Full effect tables contain all host genes. '
    'There are no biological-replicate error bars.</p>'
    '<div class="controls"><label>Tissue <select id="tissue"></select></label>'
    '<label>Cell type <select id="celltype"></select></label><label>Gene <select id="gene"></select></label></div>'
    '<svg id="genechart" viewBox="0 0 660 280" role="img" aria-label="Selected gene expression at days 2 and 7"></svg>'
    '<p id="genedetail"></p>'))
content.append(section('9. Interpretation limits and next experiments',
    '<ul><li>One pooled library per tissue–timepoint: all observed day effects also include library effects. '
    'Seven pooled organs and twelve sequencing runs do not provide biological replicates.</li>'
    '<li>Only days 2 and 7 are observed. Timing, order of intermediate events, turning points and trajectories '
    'cannot be reconstructed from these two snapshots.</li>'
    '<li>There is no unfed control. Age, time since feeding and other co-varying factors cannot be isolated. '
    'Capture, dissociation, ambient RNA and author QC selection affect the observed cell population.</li>'
    '<li>All expression measures are relative/compositional. Library depth affects detection; technical '
    'thinning and normalization checks do not create biological replication.</li>'
    '<li>Cell identities are inherited reference labels. UMAP, gene markers and clustering on the same '
    'data are descriptive diagnostics, not independent cell-identity validation.</li>'
    '<li>PCLV/CFAV/HTV load is not part of the downloaded host matrix or the atlas annotation fields. '
    'Virus-host analysis requires separate viral counts or FASTQ re-alignment. The public author script '
    'also repeats the M segment and omits the L segment in its PCLV summation; verify that expression '
    'before any future viral-load analysis.</li></ul>'
    '<p>A stronger follow-up would collect independent pools at each timepoint and additional times '
    '(for example, before feeding and 6 hours, 1, 2, 4 and 7 days afterwards), randomize processing '
    'batches, then test candidate digestive and immune genes in matched cell types using replicated '
    'pseudobulk models and targeted validation.</p>'))
content.append(section('10. Reproduce and inspect the outputs',
    '<p>See README.md, METHODS.md, the walkthrough notebook and run_all.py. '
    'The compact reproduction package excludes count matrices, AnnData intermediates and caches; '
    'its downloader restores public source files and verifies their frozen hashes. '
    'All primary results, figures, source tables, code, environment pins and input provenance are retained.</p>'
    '<pre>python3 -m venv .venv\n.venv/bin/python -m pip install -r requirements.lock.txt\n'
    '.venv/bin/python run_all.py --download</pre>'
    '<p>The analysis begins with integer count matrices, not raw reads. '
    'The optional FASTQ manifest is retained for a future alignment project; approximately 275.2 GB '
    'of FASTQ were not downloaded. See VALIDATION.json for completed checks and SHA256SUMS.txt '
    'for final package integrity.</p>'
    '<p>Source attribution: Vial et al. (2025), DOI '
    '<a href="https://doi.org/10.1016/j.xgen.2025.100924">10.1016/j.xgen.2025.100924</a>; '
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673">GEO</a>; '
    '<a href="https://aedes-cell-atlas.pasteur.cloud/">author atlas</a>; '
    '<a href="https://gitlab.pasteur.fr/hlopezma/aedescellatlas">author analysis scripts</a>; '
    '<a href="https://github.com/chanzuckerberg/single-cell-explorer/blob/main/fbs/matrix.fbs">CELL×GENE public wire schema</a>. '
    'Published supplemental tables retain their original attribution and reuse terms.</p>'))

if (TABLES/'extension_summary.csv').exists():
    from extension_report import build
    novelty_intro,new_chapter=build(img,table,section)
    content.insert(7,new_chapter)
    content.insert(0,novelty_intro)

explorer=pd.concat([genes,story],ignore_index=True).drop_duplicates(['tissue','cell_type','gene_id'])
fields=['tissue','cell_type','gene_id','abbreviation','symbol','description','mean_CP10K_day2','mean_CP10K_day7','log2_CPM_ratio_7_vs_2']
payload=explorer[fields].to_dict(orient='records')
css='''body{font-family:Inter,Arial,sans-serif;background:#f2f5f2;color:#203b3b;line-height:1.65;margin:0}main{max-width:1100px;margin:auto;padding:32px}header{padding:44px;background:#123c3c;color:#fff;border-radius:18px}header h1{font-size:38px;line-height:1.16;max-width:850px}header p{color:#d5e6dc}.eyebrow{text-transform:uppercase;letter-spacing:2px;font-size:12px;color:#f1b36e}.badges{display:flex;gap:12px;flex-wrap:wrap;margin-top:24px}.badge{background:#ffffff12;padding:10px 18px;border-radius:8px}.badge strong{font-size:22px;color:#f1b36e}section{background:white;padding:30px;margin:22px 0;border-radius:14px;border:1px solid #dfe8e1}h2{font-size:24px;line-height:1.3}a{color:#087e85}img{width:100%;height:auto}figure{margin:24px 0}figcaption{font-size:13px;color:#5c7373}.notice{background:#fdf2df;border-left:4px solid #dc813a;padding:18px;border-radius:6px}.data{border-collapse:collapse;font-size:12px;display:block;overflow:auto;max-width:100%;white-space:nowrap}.data th{background:#ecf3ee;text-align:left}.data th,.data td{padding:8px 10px;border-bottom:1px solid #e0e9e5}details{border:1px solid #dce7df;border-radius:8px;margin:20px 0;padding:14px}summary{cursor:pointer;font-weight:600}pre{overflow:auto;background:#edf3ef;padding:18px;border-radius:8px}code{font-size:.9em}.controls{display:flex;gap:20px;flex-wrap:wrap}.controls label{font-size:13px}select{display:block;max-width:300px;padding:8px;margin-top:5px;border:1px solid #bdcdc4;border-radius:6px;background:white}#genechart{width:100%;max-width:700px}footer{font-size:12px;padding:20px;color:#567}@media print{body{background:white}main{max-width:none;padding:0}section{break-inside:auto;border:0;padding:0}figure{break-inside:avoid}details{display:none}.controls,#genechart,#genedetail{display:none}header{border-radius:0}a{color:inherit}}'''
js='''const data=PAYLOAD;
const tissue=document.getElementById('tissue'), ct=document.getElementById('celltype'), gene=document.getElementById('gene');
function options(el,values){el.replaceChildren(...values.map(v=>{let o=document.createElement('option');o.value=v;o.textContent=v;return o;}));}
options(tissue,[...new Set(data.map(d=>d.tissue))]);
function types(){options(ct,[...new Set(data.filter(d=>d.tissue===tissue.value).map(d=>d.cell_type))]);genes();}
function genes(){let rows=data.filter(d=>d.tissue===tissue.value&&d.cell_type===ct.value);gene.replaceChildren(...rows.map(d=>{let o=document.createElement('option');o.value=d.gene_id;o.textContent=(d.abbreviation||d.symbol||d.gene_id)+' · '+d.gene_id;return o;}));plot();}
function plot(){let d=data.find(d=>d.tissue===tissue.value&&d.cell_type===ct.value&&d.gene_id===gene.value);if(!d)return;let v=[d.mean_CP10K_day2,d.mean_CP10K_day7],max=Math.max(...v,0.01)*1.2,y=x=>220-x/max*170;let s=document.getElementById('genechart');s.innerHTML='';const ns='http://www.w3.org/2000/svg';function el(tag,a,text){let e=document.createElementNS(ns,tag);for(let k in a)e.setAttribute(k,a[k]);if(text!==undefined)e.textContent=text;s.append(e);return e;}
el('line',{x1:90,y1:220,x2:590,y2:220,stroke:'#708582'});el('line',{x1:90,y1:40,x2:90,y2:220,stroke:'#708582'});el('text',{x:92,y:25,fill:'#203b3b','font-size':13},'Mean normalized expression (CP10K)');el('line',{x1:190,y1:y(v[0]),x2:490,y2:y(v[1]),stroke:'#809592','stroke-width':2});[190,490].forEach((x,i)=>{el('circle',{cx:x,cy:y(v[i]),r:7,fill:i?'#187F89':'#DC813A'});el('text',{x:x,y:y(v[i])-15,'text-anchor':'middle',fill:'#203b3b'},v[i].toFixed(3));el('text',{x:x,y:250,'text-anchor':'middle',fill:'#203b3b'},i?'Day 7':'Day 2');});document.getElementById('genedetail').textContent=d.gene_id+' · '+(d.description||'No product description in extracted tables')+' | observed log2 CPM ratio: '+d.log2_CPM_ratio_7_vs_2.toFixed(3)+'. Descriptive; no biological-replicate inference.';}
tissue.onchange=types;ct.onchange=genes;gene.onchange=plot;types();'''.replace('PAYLOAD',json.dumps(payload,allow_nan=False).replace('</','<\\/'))
header='''<header><div class="eyebrow">Single-cell course project · GSE281673</div><h1>After the bloodmeal:<br>two snapshots of a mosquito's cellular priorities</h1><p>A reproducible exploration of digestive, metabolic and immune expression changes in Aedes aegypti.</p><div class="badges"><div class="badge"><strong>42,173</strong><br>reconciled cells</div><div class="badge"><strong>2 + 7</strong><br>observed days</div><div class="badge"><strong>2</strong><br>tissues</div><div class="badge"><strong>1</strong><br>pooled library per condition</div></div></header>'''
page='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Mosquito bloodmeal single-cell project</title><style>'+css+'</style><main>'+header+''.join(content)+'<footer>Exploratory secondary analysis. All embedded figures and explorer data are available offline. Prepared 22 October 2026.</footer></main><script>'+js+'</script></html>'
(ROOT/'REPORT.html').write_text(page)

md=f'''# After the bloodmeal: mosquito single-cell expression changes

Open REPORT.html for the illustrated, offline report and gene explorer.

## Design

Vial et al., Cell Genomics (2025), DOI: 10.1016/j.xgen.2025.100924; GEO GSE281673.
Two tissues (midgut, fat body), two observed times (2 and 7 days after bloodmeal),
one pooled library per tissue-timepoint, seven organs per pool.
There are no independent biological replicates for time-effect inference.

## Recovered inputs

All 42,173 author-retained cells were recovered from unfiltered host-count matrices.
Per-cell UMI totals and detected-gene counts match the author atlas exactly.
19,763 host genes; 14,447 midgut and 27,726 fat-body cells.
Author reference labels are inherited; embeddings and expression summaries are recomputed.

## Main illustrative result

In author EC-like 1 midgut cells, mean CP10K expression changes are:
'''
for _,r in story.iterrows():md+=f'- {r["name"]} ({r.gene_id}): {r.mean_CP10K_day2:.3f} at day 2 → {r.mean_CP10K_day7:.3f} at day 7.\n'
md+='''
These are selected observed contrasts. They motivate follow-up on functional
priorities but do not establish a causal or universally replicated transition.
The broad peptidase program need not follow individual digestive-marker genes;
its score contrast changes direction under count thinning. Functional-program
contrasts in the midgut are especially sensitive to capture depth. See the
paired original/thinned heatmaps and program_depth_sensitivity_summary.csv.

## Analysis

1. Download public count matrices, reference metadata and supplemental gene sets; verify hashes.
2. Recover reference-selected cells and reconcile integer counts and quality metrics.
3. Compute unintegrated PCA, neighbors, UMAP and Leiden clusters; inspect markers and captured composition.
4. Compare day 7/day 2 within reference types with at least 30 cells per endpoint.
5. Report descriptive CPM ratios and candidate thresholds, not FDR-significant DEGs.
6. Assess normalization, balanced-cell subsampling and count-thinning sensitivities.
7. Score published digestion, metabolic and immune gene sets and inspect TF expression candidates.
8. Validate outputs, render the report and assemble a compact reproduction package.

## Boundaries

- Day and library are confounded; biological-replicate variance cannot be estimated.
- Two timepoints cannot establish continuous kinetics, pseudotime, response peaks or event ordering.
- Relative captured-cell composition is not absolute organism-level abundance.
- Gene-set scores summarize cohort-relative expression, not biochemical activity.
- Technical stability does not provide external biological validation.
- Viral counts are not included; FASTQ alignment was not performed.

See METHODS.md, README.md, provenance/input_sources.json and VALIDATION.json.
'''
(ROOT/'REPORT.md').write_text(md)
if (TABLES/'extension_summary.csv').exists():
    with (ROOT/'REPORT.md').open('a') as out:
        out.write('''
## Additional exploration beyond reproduction

An explicit symmetric decomposition separates captured-composition and
within-reference-type contributions to aggregate mean expression changes.
The primary common compartments contain six midgut and eleven fat-body types,
each with at least 100 cells at both observed times.

- The new analysis is a project-specific application, not a new statistical method.
- AAEL008658 illustrates an immune-associated aggregate increase largely associated
  with captured-cell composition; the fixed-composition contrast is much smaller.
- AAEL023187 is a provisional uncharacterized masked-change candidate recurring
  in four of five exact-depth draws at each of 500 and 1,000 UMIs per cell.
- No gene meets the strict primary direction-reversal rule.
- A midgut fibulin example is sensitive to the depth-qualified cell subset.

The report distinguishes reproduction, secondary reanalysis and additional
exploration. See the extension protocols/results and EXTENSION_VALIDATION.json.
These are descriptive associations in unreplicated libraries, not causal or
experimentally validated discoveries.
''')
print('Wrote report',len(page),'characters; interactive records',len(payload),flush=True)
