"""Build the editable final report and a self-contained HTML copy.

Run with python-docx in an artifact environment. The main analysis has no
dependency on this optional document-building stage.
"""
from pathlib import Path
import base64
import csv
import html
import json
import re
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'deliverables'
OUT.mkdir(parents=True, exist_ok=True)
content = json.loads((ROOT/'provenance/final_report_content.json').read_text())
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.2677), Inches(11.6929)
sec.left_margin = sec.right_margin = Inches(.75)
sec.top_margin = sec.bottom_margin = Inches(.7)
sec.footer_distance = Inches(.28)
for name in ['Normal', 'Title', 'Subtitle', 'Heading 1', 'Heading 2', 'Caption']:
    st = doc.styles[name]
    st.font.name = 'Times New Roman'
    st.font.color.rgb = RGBColor(0,0,0)
    rf = st._element.get_or_add_rPr().get_or_add_rFonts()
    for key in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:
        rf.attrib.pop(qn('w:'+key), None)
    rf.set(qn('w:ascii'),'Times New Roman')
    rf.set(qn('w:hAnsi'),'Times New Roman')
    for b in list(st._element.iter(qn('w:pBdr'))): b.getparent().remove(b)
normal = doc.styles['Normal']
normal.font.size = Pt(11.5)
normal.paragraph_format.line_spacing = 1.08
normal.paragraph_format.space_after = Pt(6)
normal.paragraph_format.widow_control = True
for name, size in [('Heading 1',13),('Heading 2',12)]:
    st = doc.styles[name]
    st.font.size = Pt(size)
    st.font.bold = True
    st.paragraph_format.space_before = Pt(9)
    st.paragraph_format.space_after = Pt(4)
    st.paragraph_format.keep_with_next = True
doc.styles['Title'].font.size = Pt(16)
doc.styles['Title'].font.bold = True
doc.styles['Title'].paragraph_format.space_after = Pt(6)
doc.styles['Title'].paragraph_format.line_spacing = 1.0
doc.styles['Caption'].font.size = Pt(9.5)
doc.styles['Caption'].font.bold = False
doc.styles['Caption'].font.italic = False
doc.styles['Caption'].paragraph_format.line_spacing = 1.0
doc.styles['Caption'].paragraph_format.space_after = Pt(7)
doc.core_properties.title = content['title']
doc.core_properties.author = content['author']
doc.core_properties.subject = 'Biology and Omics final course project'

def para(text, style=None):
    p = doc.add_paragraph(style=style)
    for part in re.split('(Aedes aegypti)', text):
        r = p.add_run(part)
        if part == 'Aedes aegypti': r.italic = True
    return p

def table(values, widths):
    t = doc.add_table(rows=len(values), cols=len(values[0]))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for j,w in enumerate(widths): t.columns[j].width = Inches(w)
    for i, row in enumerate(values):
        for j, value in enumerate(row):
            cell = t.cell(i,j)
            cell.width = Inches(widths[j])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.0
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j==0 else WD_ALIGN_PARAGRAPH.CENTER
            r=p.add_run(str(value));r.bold=i==0;r.font.size=Pt(10)
            pr=cell._tc.get_or_add_tcPr();bs=OxmlElement('w:tcBorders')
            for edge in ['top','left','bottom','right']:
                e=OxmlElement('w:'+edge)
                for k,v in [('val','single'),('sz','4'),('color','D9D9D9')]: e.set(qn('w:'+k),v)
                bs.append(e)
            pr.append(bs)
            mar=OxmlElement('w:tcMar')
            for edge in ['top','bottom','left','right']:
                e=OxmlElement('w:'+edge);e.set(qn('w:w'),'65');e.set(qn('w:type'),'dxa');mar.append(e)
            pr.append(mar)
            if i==0:
                sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'EEEEEE');pr.append(sh)
        tr=t.rows[i]._tr.get_or_add_trPr();tr.append(OxmlElement('w:cantSplit'))
    return t

# Native Word math: subscripts, fractions and summation limits stay editable.
def mr(text):
    r=OxmlElement('m:r');t=OxmlElement('m:t');t.text=text;r.append(t);return r
def sub(symbol, index):
    e=OxmlElement('m:sSub');a=OxmlElement('m:e');a.append(mr(symbol));b=OxmlElement('m:sub');b.append(mr(index));e.extend([a,b]);return e
def frac(nodes):
    e=OxmlElement('m:f');n=OxmlElement('m:num');d=OxmlElement('m:den')
    for x in nodes:n.append(x)
    d.append(mr('2'));e.extend([n,d]);return e
def summation(nodes):
    e=OxmlElement('m:nary');pr=OxmlElement('m:naryPr')
    for name,val in [('chr','∑'),('limLoc','undOvr'),('supHide','1')]:
        x=OxmlElement('m:'+name);x.set(qn('m:val'),val);pr.append(x)
    lo=OxmlElement('m:sub');lo.append(mr('k'));up=OxmlElement('m:sup');body=OxmlElement('m:e')
    for x in nodes:body.append(x)
    e.extend([pr,lo,up,body]);return e
def display_math(nodes):
    p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after=Pt(3)
    m=OxmlElement('m:oMath')
    for node in nodes:m.append(node)
    p._p.append(m)

def equations():
    display_math([mr('Δ = '),summation([sub('p','k,7'),sub('μ','k,7')]),mr(' − '),summation([sub('p','k,2'),sub('μ','k,2')]),mr(' = C + W')])
    display_math([mr('C = '),summation([mr('('),sub('p','k,7'),mr(' − '),sub('p','k,2'),mr(')'),frac([sub('μ','k,7'),mr(' + '),sub('μ','k,2')])])])
    display_math([mr('W = '),summation([frac([sub('p','k,7'),mr(' + '),sub('p','k,2')]),mr('('),sub('μ','k,7'),mr(' − '),sub('μ','k,2'),mr(')')])])

figure_specs={
    'qc':('results/final_figures/qc_both_tissues.png',6.45),
    'genes':('results/figures/main_three_gene_story.png',6.6),
    'composition':('results/final_figures/composition_depth_example.png',6.45),
    'granulocytes':('results/immune_candidates/granulocyte_selected_genes_presentation.png',6.5),
    'external':('results/external/external_context_summary.png',6.5)}
sampling=[['Tissue','Day','Organs pooled','Retained cells'],['Midgut','2','7','7,512'],['Midgut','7','7','6,935'],['Abdominal fat body','2','7','13,400'],['Abdominal fat body','7','7','14,326']]
with (ROOT/'results/immune_candidates/immune_candidates_passing.csv').open() as f: ranked=list(csv.DictReader(f))
evidence_keys=['display_label','observed_log2_ratio','standardized_log2_ratio','median_standardized_log2_ratio_at_500','median_standardized_log2_ratio_at_1000']
(ROOT/'provenance/artifact_native_table_evidence.json').write_text(json.dumps([{k:r[k] for k in evidence_keys} for r in ranked],indent=2))
candidates=[['Candidate','Observed log2 ratio','Fixed log2 ratio']]+[[r['display_label'],f"{float(r['observed_log2_ratio']):+.2f}",f"{float(r['standardized_log2_ratio']):+.2f}"] for r in ranked[:5]]
with (ROOT/'results/external/candidate_24_to_48h_contrasts.csv').open() as f: external=list(csv.DictReader(f))
external_table=[['Gene','24 h TPM','48 h TPM','log2 ratio']]+[[r['label'].split(' /')[0],f"{float(r['TPM_24h']):,.2f}",f"{float(r['TPM_48h']):,.2f}",f"{float(r['log2_TPM_ratio_48_vs_24_plus1']):+.3f}"] for r in external]
code_index=[['Entry','Purpose'],['run_all.py','Final, downstream, recovery and validation modes'],['Final_Project_Walkthrough.ipynb','Executed inspection of actual inputs and results'],['scripts/20_immune_candidates.py','Immune screen and within-granulocyte checks'],['scripts/21_external_comparison.py','Public workbook extraction and contextual comparison'],['scripts/22_final_figures.py','Final QC and reference-class overview figures'],['provenance/','Source hashes, rules, arithmetic checks and summaries']]
tables={'sampling':(sampling,[2.2,.8,1.6,1.6]),'candidates':(candidates,[3.3,1.45,1.45]),'external_table':(external_table,[2.3,1.25,1.25,1.4]),'code_index':(code_index,[3.05,3.15])}

html_parts=['<!doctype html><html lang="en"><meta charset="utf-8"><title>'+html.escape(content['title'])+'</title><style>body{max-width:900px;margin:45px auto;padding:0 24px;font:18px/1.55 Georgia,serif;color:#171717}h1{font-size:28px;line-height:1.2}h2{font-size:24px;margin-top:1.5em}h3{font-size:20px;margin-top:1.1em}p{margin:.65em 0}figure{margin:1.2em 0}figure img{width:100%;height:auto}figcaption{font-size:14px;line-height:1.35}table{border-collapse:collapse;width:100%;font-size:15px;margin:1em 0}td,th{padding:7px 9px;border:1px solid #ddd}th{background:#eee;text-align:left}.math{text-align:center;font-size:20px;padding:12px 0}a{color:#164678}@media print{body{font-size:11pt;margin:0}.page{break-before:page}.page:first-of-type{break-before:auto}}</style>']
html_parts.append('<h1>'+html.escape(content['title'])+'</h1><p>'+html.escape(content['author'])+'<br>'+html.escape(content['subtitle'])+'</p>')
para(content['title'],'Title');p=para(content['author']);p.paragraph_format.space_after=Pt(1)
p=para(content['subtitle']);p.paragraph_format.space_after=Pt(9)
for r in p.runs:r.font.size=Pt(10.5)
for page_no, blocks in enumerate(content['pages']):
    start=len(doc.paragraphs)
    html_parts.append('<section class="page">')
    for kind,text in blocks:
        if kind in ['h1','h2']:
            para(text,'Heading 1' if kind=='h1' else 'Heading 2')
            tag='h2' if kind=='h1' else 'h3';html_parts.append(f'<{tag}>{html.escape(text)}</{tag}>')
        elif kind in ['p','caption','ref']:
            p=para(text,'Caption' if kind=='caption' else None)
            if kind=='ref':
                p.paragraph_format.line_spacing=1.0
                p.paragraph_format.space_after=Pt(8)
                for r in p.runs:r.font.size=Pt(10.5)
            html_parts.append('<'+('figcaption' if kind=='caption' else 'p')+'>'+html.escape(text)+'</'+('figcaption' if kind=='caption' else 'p')+'>')
        elif kind in tables:
            values,widths=tables[kind];table(values,widths)
            html_parts.append('<table>'+''.join('<tr>'+''.join(('<th>' if i==0 else '<td>')+html.escape(str(v))+('</th>' if i==0 else '</td>') for v in row)+'</tr>' for i,row in enumerate(values))+'</table>')
        elif kind=='equation':
            equations()
            html_parts.append('<div class="math">Δ = Σ<sub>k</sub> p<sub>k,7</sub>μ<sub>k,7</sub> − Σ<sub>k</sub> p<sub>k,2</sub>μ<sub>k,2</sub> = C + W<br>C = Σ<sub>k</sub> (p<sub>k,7</sub> − p<sub>k,2</sub>)(μ<sub>k,7</sub> + μ<sub>k,2</sub>)/2<br>W = Σ<sub>k</sub> (p<sub>k,7</sub> + p<sub>k,2</sub>)(μ<sub>k,7</sub> − μ<sub>k,2</sub>)/2</div>')
        elif kind=='figure':
            fp,width=figure_specs[text];path=ROOT/fp
            p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next=True;p.paragraph_format.space_after=Pt(2)
            pic=p.add_run().add_picture(str(path),width=Inches(width));pic._inline.docPr.set('descr',text+' scientific figure from project result tables')
            html_parts.append('<figure><img alt="'+html.escape(text)+'" src="data:image/png;base64,'+base64.b64encode(path.read_bytes()).decode()+'"></figure>')
    if page_no:doc.paragraphs[start].paragraph_format.page_break_before=True
    html_parts.append('</section>')

footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.CENTER
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
doc.save(OUT/'Mosquito_Final_Report.docx')
html_parts.append('<h2>Supplementary scientific figures</h2><p>These support the main report and retain technical checks and reference-cell context.</p>')
supp=[('results/final_figures/midgut_broad_reference_umap.png','Visual grouping of inherited midgut labels on unintegrated UMAP. Grouping is not new annotation.'),('results/final_figures/fatbody_broad_reference_umap.png','Visual grouping of inherited fat-body labels. Day and library remain confounded.'),('results/immune_candidates/immune_candidate_composition_and_depth.png','All 22 original effect-eligible immune-set candidates and selected depth checks. Nine pass the exploratory screen.'),('results/immune_candidates/granulocyte_expression_and_detection.png','Technical matching in the same observed granulocytes. Draws do not represent biological replication.'),('results/immune_candidates/immune_candidate_reference_type_specificity.png','Cross-type expression of selected genes. Lysozyme and VLG-1 are not granulocyte-specific.')]
for fp,caption in supp:
    html_parts.append('<figure><img src="data:image/png;base64,'+base64.b64encode((ROOT/fp).read_bytes()).decode()+'"><figcaption>'+html.escape(caption)+'</figcaption></figure>')
html_parts.append('</html>')
(OUT/'Mosquito_Final_Report.html').write_text(''.join(html_parts))
words=sum(len(t.split()) for page in content['pages'] for k,t in page if k not in ['ref','figure','equation'])
(ROOT/'provenance/final_report_build.json').write_text(json.dumps({'planned_pages':9,'main_scientific_figures':5,'supplementary_html_figures':len(supp),'words_in_main_prose_and_captions_excluding_references_and_tables':words,'native_Word_equations':3},indent=2))
print(json.dumps({'docx':str(OUT/'Mosquito_Final_Report.docx'),'html':str(OUT/'Mosquito_Final_Report.html'),'words':words}))
