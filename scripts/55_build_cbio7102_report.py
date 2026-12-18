"""Build the final report from reviewed prose and immutable analysis outputs.

Uses python-docx for editable prose/equations. Rendering is a separate step.
"""
from pathlib import Path
import base64,hashlib,html,json,re
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'deliverables'
C=json.loads((ROOT/'provenance/final_report_v10_content.json').read_text())
if 'REPOSITORY_COMMIT_PENDING' in json.dumps(C):
 import os
 assert os.environ.get('REPORT_PREVIEW_ONLY')=='1', 'Repository analysis commit must be verified before the final build'
STEM='CBIO7102_Final_Report_Dec18'
OUT.mkdir(exist_ok=True)
doc=Document()
s=doc.sections[0]
s.page_width,s.page_height=Inches(8.2677),Inches(11.6929)
s.left_margin=s.right_margin=Inches(.75)
s.top_margin=s.bottom_margin=Inches(.7)
s.footer_distance=Inches(.28)
for name in ['Normal','Title','Heading 1','Heading 2','Caption','Footer']:
 st=doc.styles[name];st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0)
 rf=st.element.get_or_add_rPr().get_or_add_rFonts()
 for a in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:rf.attrib.pop(qn('w:'+a),None)
 for a in ['ascii','hAnsi','cs']:rf.set(qn('w:'+a),'Times New Roman')
 for border in st.element.xpath('./w:pPr/w:pBdr'):border.getparent().remove(border)
normal=doc.styles['Normal'];normal.font.size=Pt(11.5)
normal.paragraph_format.line_spacing=1.08
normal.paragraph_format.space_after=Pt(6)
normal.paragraph_format.widow_control=True
for name,size in [('Heading 1',13),('Heading 2',12)]:
 st=doc.styles[name];st.font.size=Pt(size);st.font.bold=True
 st.paragraph_format.space_before=Pt(9);st.paragraph_format.space_after=Pt(4)
 st.paragraph_format.keep_with_next=True
st=doc.styles['Title'];st.font.size=Pt(17);st.font.bold=True
st.paragraph_format.line_spacing=1.0;st.paragraph_format.space_after=Pt(7)
st=doc.styles['Caption'];st.font.size=Pt(9.5);st.font.italic=False;st.font.bold=False
st.paragraph_format.line_spacing=1.02;st.paragraph_format.space_after=Pt(8)
st.paragraph_format.keep_with_next=False;st.paragraph_format.keep_together=True
# Match the simple typography of the preceding report.
def add_link(p,label,url):
 link=OxmlElement('w:hyperlink');link.set(qn('r:id'),p.part.relate_to(url,RT.HYPERLINK,is_external=True))
 rr=OxmlElement('w:r');pr=OxmlElement('w:rPr');cc=OxmlElement('w:color');cc.set(qn('w:val'),'174A74');pr.append(cc)
 rr.append(pr);tt=OxmlElement('w:t');tt.text=label;rr.append(tt);link.append(rr);p._p.append(link)

def para(text,style=None):
 p=doc.add_paragraph(style=style)
 for part in re.split(r'(https?://\S+|Aedes aegypti)',text):
  if part.startswith('http'):
   url=part.rstrip('.');add_link(p,url,url)
   if part.endswith('.'):p.add_run('.')
  else:
   rr=p.add_run(part)
   if part=='Aedes aegypti':rr.italic=True
 return p

def mr(t):
 r=OxmlElement('m:r');v=OxmlElement('m:t');v.text=t;r.append(v);return r

def sub(sym,index):
 x=OxmlElement('m:sSub');e=OxmlElement('m:e');e.append(mr(sym))
 i=OxmlElement('m:sub');i.append(mr(index));x.extend([e,i]);return x

def frac(num,den):
 f=OxmlElement('m:f');n=OxmlElement('m:num');d=OxmlElement('m:den')
 n.extend(num);d.extend(den);f.extend([n,d]);return f

def summ(nodes):
 e=OxmlElement('m:nary');pr=OxmlElement('m:naryPr')
 for name,value in [('chr','∑'),('limLoc','undOvr'),('supHide','1')]:
  z=OxmlElement('m:'+name);z.set(qn('m:val'),value);pr.append(z)
 lo=OxmlElement('m:sub');lo.append(mr('k'));up=OxmlElement('m:sup');body=OxmlElement('m:e');body.extend(nodes)
 e.extend([pr,lo,up,body]);return e

def display(nodes):
 p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
 p.paragraph_format.space_before=Pt(2);p.paragraph_format.space_after=Pt(5)
 p.paragraph_format.keep_with_next=True
 m=OxmlElement('m:oMath');m.extend(nodes);p._p.append(m)

mathhtml={
 'cp10k':'x<sub>gi</sub> = 10,000 × c<sub>gi</sub> / L<sub>i</sub>',
 'actual':'M<sub>t</sub> = Σ<sub>k</sub> (n<sub>kt</sub>/N<sub>t</sub>)μ<sub>kt</sub> = Σ<sub>k</sub> p<sub>kt</sub>μ<sub>kt</sub>',
 'same':'q<sub>k</sub> = (p<sub>k2</sub> + p<sub>k7</sub>)/2, &nbsp; S<sub>t</sub> = Σ<sub>k</sub> q<sub>k</sub>μ<sub>kt</sub>',
 'decomposition':'Δ = M<sub>7</sub> − M<sub>2</sub> = C + W<br>W = S<sub>7</sub> − S<sub>2</sub> = Σ<sub>k</sub> q<sub>k</sub>(μ<sub>k7</sub> − μ<sub>k2</sub>)<br>C = Δ − W = Σ<sub>k</sub> (p<sub>k7</sub> − p<sub>k2</sub>)(μ<sub>k7</sub> + μ<sub>k2</sub>)/2'
}
def equation(kind):
 if kind=='cp10k':display([sub('x','gi'),mr(' = 10,000 × '),frac([sub('c','gi')],[sub('L','i')])])
 elif kind=='actual':display([sub('M','t'),mr(' = '),summ([frac([sub('n','kt')],[sub('N','t')]),sub('μ','kt')]),mr(' = '),summ([sub('p','kt'),sub('μ','kt')])])
 elif kind=='same':display([sub('q','k'),mr(' = '),frac([sub('p','k2'),mr(' + '),sub('p','k7')],[mr('2')]),mr(',     '),sub('S','t'),mr(' = '),summ([sub('q','k'),sub('μ','kt')])])
 elif kind=='decomposition':
  display([mr('Δ = '),sub('M','7'),mr(' − '),sub('M','2'),mr(' = C + W')])
  display([mr('W = '),sub('S','7'),mr(' − '),sub('S','2'),mr(' = '),summ([sub('q','k'),mr('('),sub('μ','k7'),mr(' − '),sub('μ','k2'),mr(')')])])
  display([mr('C = Δ − W = '),summ([mr('('),sub('p','k7'),mr(' − '),sub('p','k2'),mr(')'),frac([sub('μ','k7'),mr(' + '),sub('μ','k2')],[mr('2')])])])

def linked_reference(text):
 p=doc.add_paragraph();p.paragraph_format.line_spacing=1.0
 p.paragraph_format.space_after=Pt(4)
 for part in re.split(r'(https?://\S+)',text):
  if part.startswith('http'):
   clean=part.rstrip('.')
   rel=p.part.relate_to(clean,RT.HYPERLINK,is_external=True)
   link=OxmlElement('w:hyperlink');link.set(qn('r:id'),rel)
   rr=OxmlElement('w:r');pr=OxmlElement('w:rPr');color=OxmlElement('w:color');color.set(qn('w:val'),'174A74');pr.append(color)
   sz=OxmlElement('w:sz');sz.set(qn('w:val'),'20');pr.append(sz);rr.append(pr)
   tt=OxmlElement('w:t');tt.text=clean;rr.append(tt);link.append(rr);p._p.append(link)
   if part.endswith('.'):p.add_run('.')
  else:p.add_run(part)
 for rr in p.runs:rr.font.size=Pt(10)
 return p

h=['<!doctype html><html lang="en"><meta charset="utf-8"><title>'+html.escape(C['title'])+'</title><style>body{max-width:900px;margin:36px auto;padding:0 24px;font:17px/1.5 Georgia,serif;color:#171717}h1{font-size:28px;line-height:1.2}h2{font-size:22px;margin-top:1.2em}h3{font-size:19px;margin-top:1em}p{margin:.6em 0}figure{margin:1em 0;break-inside:avoid}figure img{width:100%;height:auto}figcaption{font-size:14px;line-height:1.35}.eq{text-align:center;margin:14px 0;font-size:19px}.ref{font-size:14px}a{color:#174a74}@media print{body{font-size:11.5pt;margin:0}h2,h3{break-after:avoid}figure{break-inside:avoid}}</style>']
para(C['title'],'Title');p=para(C['author']);p.paragraph_format.space_after=Pt(1)
p=para(C['course']);p.paragraph_format.space_after=Pt(1)
p=para(C['date']);p.paragraph_format.space_after=Pt(8)
for rr in p.runs:rr.font.size=Pt(10.5)
h.append('<h1>'+html.escape(C['title'])+'</h1><p>'+html.escape(C['author'])+'<br>'+html.escape(C['course'])+'<br>'+html.escape(C['date'])+'</p>')
captionwords=0
for block in C['blocks']:
 k,t=block['kind'],block['text']
 if k in ['h1','h2']:
  para(t,'Heading 1' if k=='h1' else 'Heading 2');tag='h2' if k=='h1' else 'h3';h.append(f'<{tag}>{html.escape(t)}</{tag}>')
 elif k=='p':para(t);h.append('<p>'+html.escape(t)+'</p>')
 elif k=='eq':equation(t);h.append('<div class="eq">'+mathhtml[t]+'</div>')
 elif k=='figure':
  spec=C['figures'][t];path=ROOT/spec['path'];assert path.exists(),path
  p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
  p.paragraph_format.space_after=Pt(2);p.paragraph_format.keep_with_next=True
  pic=p.add_run().add_picture(str(path),width=Inches(spec.get('width',6.7)))
  pic._inline.docPr.set('descr',spec['alt'])
  para(spec['caption'],'Caption')
  h.append('<figure><img alt="'+html.escape(spec['alt'])+'" src="data:image/png;base64,'+base64.b64encode(path.read_bytes()).decode()+'"><figcaption>'+html.escape(spec['caption'])+'</figcaption></figure>')
  captionwords+=len(re.findall(r"\b[\w]+(?:[-'][\w]+)*\b",spec['caption']))
p=para('References','Heading 1')
h.append('<h2>References</h2>')
for text in C['references']:
 assert 'under verification' not in text
 linked_reference(text)
 txt=html.escape(text);txt=re.sub(r'(https?://[^\s<]+)',r'<a href="\1">\1</a>',txt)
 h.append('<p class="ref">'+txt+'</p>')
footer=s.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.CENTER
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
doc.core_properties.title=C['title'];doc.core_properties.author=C['author']
doc.core_properties.subject='CBIO 7102 Final Project, December 2026'
doc.save(OUT/(STEM+'.docx'))
h.append('</html>');(OUT/(STEM+'.html')).write_text(''.join(h))
# Count conservatively: include title, metadata, headings, abstract and equations.
texts=[C['title'],C['author'],C['course'],C['date']]+[x['text'] for x in C['blocks'] if x['kind'] not in ['figure','eq']]
bodywords=sum(len(re.findall(r"\b[\w]+(?:[-'][\w]+)*\b",x)) for x in texts)
mathwords=sum(len(re.findall(r'\w+',re.sub('<[^>]*>',' ',v))) for v in mathhtml.values())
assert bodywords+mathwords<3000,(bodywords,mathwords)
review={'version':10,'word_count_excluding_figures_captions_references':bodywords+mathwords,'body_headings_title_metadata_words':bodywords,'equation_tokens_conservatively_counted':mathwords,'caption_words':captionwords,'words_including_captions_excluding_references':bodywords+mathwords+captionwords,'scientific_figures':len(C['figures']),'native_equation_count':6,'source_content_sha256':hashlib.sha256((ROOT/'provenance/final_report_v10_content.json').read_bytes()).hexdigest(),'outputs':[str(OUT/(STEM+e)) for e in ['.docx','.html']]}
(ROOT/'provenance/final_report_v10_build.json').write_text(json.dumps(review,indent=2)+'\n')
print(json.dumps(review))
