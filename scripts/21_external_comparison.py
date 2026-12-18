"""Independent bulk-gut context from Hixson et al. (eLife 2022).

Uses published condition-level TPM summaries, not individual replicate counts.
The 4-6/24/48-hour comparison is not a replication of day-2/day-7 single-cell
contrasts. All target IDs, including missing curated-panel IDs, are reported.
No extra Excel engine is required: the small source workbooks are read with
the Python standard library, using their cached cell values.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import posixpath
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile


DOI = 'https://doi.org/10.7554/eLife.76132'
ARTICLE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9113746/'
CDN = 'https://cdn.elifesciences.org/articles/76132/'
FILES = {n: f'elife-76132-supp{n}-v2.xlsx' for n in (3, 4, 5, 6, 9)}
TARGETS = {
    'AAEL012340': 'Lipase 1',
    'AAEL002360': 'CHYM / endopeptidase',
    'AAEL004522': 'GAM1 / gambicin',
    'AAEL008658': 'LRIM16 / leucine-rich immune protein',
    'AAEL023187': 'Uncharacterized candidate',
}
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
      'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}


def xlsx_sheets(path):
    """Return (sheet name, rows) with Excel row/column positions preserved."""
    with zipfile.ZipFile(path) as z:
        strings = []
        if 'xl/sharedStrings.xml' in z.namelist():
            root = ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings = [''.join(si.itertext()) for si in root.findall('m:si', NS)]
        relroot = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        relations = {r.attrib['Id']: r.attrib['Target'] for r in relroot}
        book = ET.fromstring(z.read('xl/workbook.xml'))
        for sheet in book.findall('m:sheets/m:sheet', NS):
            target = relations[sheet.attrib[f"{{{NS['r']}}}id"]]
            member = (target.lstrip('/') if target.startswith('/')
                      else posixpath.normpath(posixpath.join('xl', target)))
            xml = ET.fromstring(z.read(member))
            rows = []
            for row in xml.findall('m:sheetData/m:row', NS):
                i = int(row.attrib['r']) - 1
                while len(rows) <= i:
                    rows.append([])
                for c in row.findall('m:c', NS):
                    letters = re.match(r'[A-Z]+', c.attrib['r']).group()
                    j = 0
                    for letter in letters:
                        j = 26*j + ord(letter)-ord('A')+1
                    j -= 1
                    while len(rows[i]) <= j:
                        rows[i].append(None)
                    typ = c.attrib.get('t')
                    v = c.find('m:v', NS)
                    if typ == 'inlineStr':
                        value = ''.join(c.find('m:is', NS).itertext())
                    elif v is None or v.text is None:
                        value = None
                    elif typ == 's':
                        value = strings[int(v.text)]
                    elif typ == 'b':
                        value = bool(int(v.text))
                    else:
                        try:
                            value = float(v.text)
                        except ValueError:
                            value = v.text
                    rows[i][j] = value
            yield sheet.attrib['name'], rows


def write_csv(path, rows, columns=None):
    if columns is None:
        columns = list(rows[0]) if rows else []
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--download', action='store_true', help='Fetch missing open-access source workbooks')
    args = parser.parse_args()
    root = args.root.resolve()
    source = root/'data/external'
    out = root/'results/external'
    provenance = root/'provenance'
    for folder in (source, out, provenance):
        folder.mkdir(parents=True, exist_ok=True)
    manifest_path = source/'source_manifest.json'
    previous_manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else None
    frozen_hashes = ({Path(r['path']).name:r['sha256'] for r in previous_manifest['files']}
                     if previous_manifest else {})
    for filename in FILES.values():
        path = source/filename
        if not path.exists() and args.download:
            urllib.request.urlretrieve(CDN+filename, path)
        if not path.exists():
            raise FileNotFoundError(f'{path} missing; run with --download')
        if not zipfile.is_zipfile(path):
            raise ValueError(f'Invalid source XLSX: {path}')
        if filename in frozen_hashes and sha256(path) != frozen_hashes[filename]:
            raise ValueError(f'External source hash changed: {filename}')

    # Keep exact source sheet and cell numbers for each exported observation.
    timecourse = []
    regional = []
    body = []
    found = {gene: [] for gene in TARGETS}
    for n in (4, 5, 6):
        for sheet, rows in xlsx_sheets(source/FILES[n]):
            for row_i, row in enumerate(rows):
                if not row or row[0] not in TARGETS:
                    continue
                gene = row[0]
                found[gene].append({'file': FILES[n], 'sheet': sheet, 'row': row_i+1})
                if n == 4:
                    assert sheet in ['Lipid Digestion', 'Peptidases'], sheet
                    columns = [(3, 'Sugar-fed', None), (9, '4-6 h', 6),
                               (10, '24 h', 24), (11, '48 h', 48)]
                elif n == 5 and sheet == 'BF Kinetic':
                    columns = [(15, 'Sugar-fed', None), (16, '4-6 h', 6),
                               (17, '24 h', 24), (18, '48 h', 48)]
                else:
                    columns = []
                for j, condition, hour in columns:
                    value = float(row[j])
                    assert math.isfinite(value) and value >= 0
                    timecourse.append({'gene_id': gene, 'label': TARGETS[gene],
                        'condition': condition, 'hours_post_bloodmeal': hour,
                        'published_TPM': value, 'source_file': FILES[n],
                        'source_sheet': sheet, 'source_row': row_i+1,
                        'source_column_one_based': j+1})
                if n == 5 and sheet == 'BF Regions':
                    for j, diet, region in [(15, 'Sugar-fed', 'Anterior midgut'),
                            (16, '24 h blood-fed', 'Anterior midgut'),
                            (17, 'Sugar-fed', 'Posterior midgut'),
                            (18, '24 h blood-fed', 'Posterior midgut')]:
                        regional.append({'gene_id':gene, 'label':TARGETS[gene],
                            'condition':diet, 'region':region, 'published_TPM':float(row[j]),
                            'source_file':FILES[n], 'source_sheet':sheet,
                            'source_row':row_i+1, 'source_column_one_based':j+1})
                if n == 5 and sheet == 'Body':
                    for j, part in enumerate(['Head', 'Thorax', 'Abdomen', 'Gut',
                                             'Malpighian tubules', 'Ovaries'], start=17):
                        body.append({'gene_id':gene, 'label':TARGETS[gene], 'body_part':part,
                            'published_TPM':float(row[j]), 'source_file':FILES[n],
                            'source_sheet':sheet, 'source_row':row_i+1,
                            'source_column_one_based':j+1})

    # One unique condition-level value per matched gene. No replicate values are invented.
    lookup = {(r['gene_id'],r['condition']):r['published_TPM'] for r in timecourse}
    assert len(lookup) == len(timecourse) == 16
    contrasts = []
    for gene, label in TARGETS.items():
        if (gene,'24 h') not in lookup:
            continue
        a, b = lookup[gene,'24 h'], lookup[gene,'48 h']
        logratio = math.log2((b+1)/(a+1))
        contrasts.append({'gene_id':gene, 'label':label, 'TPM_24h':a, 'TPM_48h':b,
            'log2_TPM_ratio_48_vs_24_plus1':logratio,
            'direction_24_to_48h':'increase' if logratio > 0 else 'decrease',
            'interpretation':'independent early bulk-gut context; not D2-D7 validation'})
    mapping = [{'gene_id':g, 'project_label':label,
                'exact_AAEL_match':bool(found[g]),
                'timecourse_available':(g,'24 h') in lookup,
                'status':'exact ID in published curated tables' if found[g] else
                         'not present in selected curated tables; expression status unknown',
                'source_locations':json.dumps(found[g],ensure_ascii=False)}
               for g,label in TARGETS.items()]
    write_csv(out/'candidate_timecourse_TPM.csv',timecourse)
    write_csv(out/'candidate_24_to_48h_contrasts.csv',contrasts)
    write_csv(out/'candidate_exact_ID_mapping.csv',mapping)
    write_csv(out/'candidate_anterior_posterior_TPM.csv',regional)
    write_csv(out/'candidate_bodypart_TPM.csv',body)

    rep_rows = []
    for _, rows in xlsx_sheets(source/FILES[9]):
        for row in rows[1:]:
            if not row or row[0] != 'Aedes aegypti':
                continue
            rep_rows.append(dict(zip(['species','sample','biological_replicates',
                                     'diet_and_time','minimum_individuals_per_replicate'],row[:5])))
    write_csv(out/'source_replicate_design.csv',rep_rows)

    # Gene-wise scaled profiles preserve temporal shape, not comparable absolute RNA output.
    import os
    os.environ.setdefault('MPLCONFIGDIR',str(root/'.cache/matplotlib'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,
                         'axes.spines.right':False,'svg.fonttype':'none'})
    colors = {'AAEL012340':'#C77F3E', 'AAEL002360':'#657580',
              'AAEL004522':'#17818C', 'AAEL008658':'#A45C91'}
    shortlabels = {'AAEL012340':'Lipase 1','AAEL002360':'CHYM',
                   'AAEL004522':'GAM1','AAEL008658':'LRIM16'}
    fig,axes = plt.subplots(1,2,figsize=(11,3.8),gridspec_kw={'width_ratios':[1.25,1]})
    conditions = ['Sugar-fed','4-6 h','24 h','48 h']
    for row in contrasts:
        gene = row['gene_id']; vals = np.array([lookup[gene,c] for c in conditions])
        axes[0].plot(range(4),100*vals/vals.max(),marker='o',linewidth=2,
                     color=colors[gene],label=shortlabels[gene])
    axes[0].set(xticks=range(4),xticklabels=conditions,
                ylabel='Published TPM / gene maximum (%)',ylim=(-4,105),
                title='A   Independent whole-gut time course')
    axes[0].legend(frameon=False,ncol=2,loc='upper left',fontsize=10)
    yy=np.arange(len(contrasts));vv=[r['log2_TPM_ratio_48_vs_24_plus1'] for r in contrasts]
    axes[1].barh(yy,vv,color=[colors[r['gene_id']] for r in contrasts],height=.6)
    axes[1].set(yticks=yy,yticklabels=[shortlabels[r['gene_id']] for r in contrasts],
                xlabel='log2[(TPM at 48 h + 1)/(TPM at 24 h + 1)]',
                xlim=(-8.5,1.8),title='B   24 to 48 h contrast')
    axes[1].axvline(0,color='#444444',linewidth=.8)
    axes[1].invert_yaxis()
    for y,v in zip(yy,vv):
        if v < -2:
            axes[1].text(v/2,y,f'{v:.2f}',ha='center',va='center',
                         fontsize=10,color='white',fontweight='bold')
        else:
            axes[1].text(v-.12 if v<0 else v+.12,y,f'{v:.2f}',
                          ha='right' if v<0 else 'left',va='center',fontsize=10)
    fig.tight_layout(pad=1.1)
    for ext in ('png','svg'):
        fig.savefig(out/f'external_context_summary.{ext}',dpi=220,bbox_inches='tight')
    plt.close(fig)

    # A separate anatomical figure does not mix sugar-fed and blood-fed regions.
    gam=[r for r in regional if r['gene_id']=='AAEL004522']
    gam_lookup={(r['condition'],r['region']):r['published_TPM'] for r in gam}
    anatomy=[]
    for diet in ['Sugar-fed','24 h blood-fed']:
        ant=gam_lookup[diet,'Anterior midgut'];post=gam_lookup[diet,'Posterior midgut']
        anatomy.append({'gene_id':'AAEL004522','condition':diet,
                        'anterior_TPM':ant,'posterior_TPM':post,
                        'anterior_to_posterior_TPM_ratio':ant/post})
    write_csv(out/'GAM1_anatomical_ratios.csv',anatomy)

    limitation = [
        'This is independent anatomical and early temporal context, not replication of the D2-D7 contrast.',
        'The external endpoint is 48 hours (day 2); there is no day-7 measurement.',
        'Whole gut and dissected regions are bulk tissues, not EC-like 1 or granulocyte populations.',
        'The source used chicken blood and a different laboratory protocol/colony from the single-cell study.',
        'Published condition-level TPM summaries do not expose replicate-level values in these workbooks.',
        'TPM and mean per-cell CP10K differ in assay and weighting; absolute magnitudes are not compared.',
        'Abdomen is not purified fat body. LRIM16 gut decrease does not test the fat-body composition result.',
        'An ID missing from curated functional tables is not evidence of zero expression or an absent gene.',
        'No p-values, FDR estimates, error bars or biological confidence intervals are calculated from these summaries.'
    ]
    summary = {
        'analysis':'independent public bulk-gut context',
        'source_publication':{'citation':'Hixson et al. eLife 2022;11:e76132',
             'doi':DOI,'article':ARTICLE,'bioproject':'PRJNA789580',
             'license':'Creative Commons Attribution (article and associated supplementary material)',
             'assay':'Lexogen QuantSeq 3-prime mRNA-seq, Illumina NextSeq 500; Salmon gene TPM summaries'},
        'available_timepoints':['sugar-fed','4-6 h after chicken bloodmeal','24 h','48 h'],
        'source_replicates':{'bloodfed_whole_gut_each_time':3,'sugarfed_whole_gut':6,
                             'regional_each_condition':3,
                             'replicate_values_available_in_selected_tables':False},
        'exact_targets_requested':list(TARGETS),'matched_timecourse_genes':4,
        'missing_curated_panel_gene':'AAEL023187',
        'published_TPM_contrasts_24_to_48h':contrasts,
        'GAM1_anatomy':anatomy,
        'directional_description':'Lipase 1 and CHYM decline after a 24h peak; GAM1 increases from 24 to 48h; LRIM16 declines in whole gut.',
        'interpretation':'The early digestive/antimicrobial contrast provides context for selected genes. It does not validate a day-7 effect or fat-body granulocyte expansion.',
        'limitations':limitation,
        'checks':{'exact_AAEL_matching':True,'no_gene_imputation':True,
                  'unique_gene_condition_rows':len(timecourse),
                  'nonnegative_finite_TPM':all(r['published_TPM']>=0 and math.isfinite(r['published_TPM']) for r in timecourse),
                  'no_inferential_columns':True},
        'figure':'results/external/external_context_summary.png'
    }
    (provenance/'external_comparison_summary.json').write_text(json.dumps(summary,indent=2))
    manifest={'source_publication':DOI,
              'accessed_utc':(previous_manifest['accessed_utc'] if previous_manifest
                              else datetime.now(timezone.utc).isoformat()),
              'source_url_template':CDN,'files':[{'path':str((source/f).relative_to(root)),
                    'url':CDN+f,'sha256':sha256(source/f),'bytes':(source/f).stat().st_size}
                    for f in FILES.values()],
              'version':'final publication v2 supplementary workbooks',
              'unused_archive':'Accepted-manuscript v1 archive was not used in analysis or included in delivery.'}
    manifest_path.write_text(json.dumps(manifest,indent=2))
    md = ['# Independent external context',
          '\nSource: Hixson et al. (2022), '+DOI+'; BioProject PRJNA789580.',
          '\nThis stage uses condition-level TPM summaries from final published v2 supplementary tables, without reconstructing biological replicates.',
          '\n## Observations',
          '\nFour of five requested exact AAEL IDs are present in the selected panels. AAEL023187 is unlisted; its expression status is unknown.',
          '\n| Gene | 24 h TPM | 48 h TPM | log2 ratio with +1 |',
          '|---|---:|---:|---:|']
    md += [f"| {r['gene_id']} ({shortlabels[r['gene_id']]}) | {r['TPM_24h']:.2f} | {r['TPM_48h']:.2f} | {r['log2_TPM_ratio_48_vs_24_plus1']:.3f} |" for r in contrasts]
    md += ['\nGAM1 anterior/posterior TPM ratios are '+', '.join(f"{r['anterior_to_posterior_TPM_ratio']:.1f} in {r['condition']}" for r in anatomy)+'. These are transcript concentration ratios, not cell abundance or absolute organ output.',
           '\n## Interpretation and limits']
    md += ['\n- '+s for s in limitation]
    md += ['\n## Reproduction', '\nRun `python scripts/21_external_comparison.py` from the final-project root. Add `--download` only if the included source XLSX files are missing.',
           '\nEach extracted value records its workbook, worksheet and original row/column. Source bytes are hashed in `data/external/source_manifest.json`.']
    (provenance/'external_comparison_summary.md').write_text('\n'.join(md)+'\n')
    print(json.dumps({'matched_timecourse_genes':4,'missing':'AAEL023187',
                      'output':str(out),'interpretation':'independent context only'},indent=2))


if __name__ == '__main__':
    main()
