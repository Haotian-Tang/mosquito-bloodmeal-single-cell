"""Read-only extraction of published XLSX source tables using the XLSX XML schema."""
from pathlib import Path
import zipfile,xml.etree.ElementTree as ET,json,csv,re
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'provenance/paper_supplements'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def sheets(path):
    z=zipfile.ZipFile(path);strings=[]
    if 'xl/sharedStrings.xml' in z.namelist():
        strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS)]
    rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
    targets={x.attrib['Id']:x.attrib['Target'] for x in rel}
    wb=ET.fromstring(z.read('xl/workbook.xml'))
    for s in wb.find('s:sheets',NS):
        key=s.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']
        target=targets[key];target=target.lstrip('/') if target.startswith('/') else 'xl/'+target
        rows=[]
        for r in ET.fromstring(z.read(target)).findall('.//s:sheetData/s:row',NS):
            vals={}
            for c in r:
                col=re.match(r'[A-Z]+',c.attrib['r'])[0];idx=0
                for a in col:idx=idx*26+ord(a)-64
                v=c.find('s:v',NS);val='' if v is None else v.text or ''
                if c.attrib.get('t')=='s':val=strings[int(val)]
                elif c.attrib.get('t')=='inlineStr':val=''.join(c.find('s:is',NS).itertext())
                vals[idx-1]=val
            rows.append([vals.get(i,'') for i in range(max(vals,default=-1)+1)])
        if not rows:continue
        header=rows[0]
        yield s.attrib['name'],[dict(zip(header,row+['']*(len(header)-len(row)))) for row in rows[1:]]

sets={};annotations={};setrows=[]
for sheet,rows in sheets(P/'mmc7.xlsx'):
    key='KEGG Pathway' if sheet=='Metabolism' else 'SubClass'
    for row in rows:
        g=row.get('Gene ID','');term=row.get(key,'').strip()
        if not g.startswith('AAEL') or not term or term=='N/A':continue
        name=sheet+' | '+term
        sets.setdefault(name,set()).add(g)
        setrows.append(dict(gene_id=g,collection=sheet,program=term,source='Table S12 / mmc7.xlsx',sheet=sheet))
def useful(s):return bool(s) and s not in ['N/A','NA','unspecified product','None','nan']
for file in ['mmc2.xlsx','mmc3.xlsx','mmc4.xlsx','mmc7.xlsx','mmc8.xlsx']:
    for sheet,rows in sheets(P/file):
        for row in rows:
            g=row.get('Gene ID','')
            if not g.startswith('AAEL'):continue
            entry=annotations.setdefault(g,dict(gene_id=g,symbol='',description='',abbreviation='',GO_process_ids='',GO_processes='',GO_function_ids='',GO_functions=''))
            for key,value in row.items():
                if not useful(value):continue
                k=str(key).lower()
                if 'description' in k and ('drosophila' not in k and 'anopheles' not in k):
                    if not useful(entry['description']) or entry['description'].lower()=='unspecified product':entry['description']=value
                if ('symbol' in k or key=='Symbol') and 'drosophila' not in k and 'anopheles' not in k:
                    if not entry['symbol']:entry['symbol']=value
                if k=='abbrevation' and not entry['abbreviation']:entry['abbreviation']=value
                if key=='Computed GO Process IDs':entry['GO_process_ids']=value
                if key=='Computed GO Processes':entry['GO_processes']=value
                if key=='Computed GO Function IDs':entry['GO_function_ids']=value
                if key=='Computed GO Functions':entry['GO_functions']=value
for sheet,rows in sheets(P/'mmc3.xlsx'):
    if sheet not in ['Digestion_Hixson 2021','Immunity_Hixson 2021']:continue
    collection='Digestion' if sheet.startswith('Digestion') else 'Immune family'
    key='Group' if collection=='Digestion' else 'Family'
    for row in rows:
        g=row.get('Gene ID','');term=row.get(key,'').strip()
        if not g.startswith('AAEL') or not term or term=='-':continue
        sets.setdefault(collection+' | '+term,set()).add(g)
        setrows.append(dict(gene_id=g,collection=collection,program=term,source='Table S7 / mmc3.xlsx',sheet=sheet))
sets={k:sorted(v) for k,v in sets.items()}
(ROOT/'data/gene_sets.json').write_text(json.dumps(sets,indent=2))
for name,rows in [('gene_set_membership.csv',setrows),('gene_annotation.csv',list(annotations.values()))]:
    with (ROOT/'data'/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(ROOT/'provenance/gene_set_sources.json').write_text(json.dumps(dict(source='Published Table S12',
    archive='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12366660/supplementaryFiles',
    article='https://doi.org/10.1016/j.xgen.2025.100924',input_file='mmc7.xlsx',
    method='S12: Metabolism by KEGG Pathway, Immunity by SubClass. S7: Digestion by Group, Immune family by Family. Unique AAEL IDs.',
    programs=len(sets),annotations=len(annotations)),indent=2))
print('Extracted',len(sets),'programs,',len(annotations),'gene annotations')
