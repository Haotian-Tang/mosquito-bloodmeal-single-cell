"""Package final project code, outputs and optional processed data with checksums."""
from pathlib import Path
import argparse
import ast
import hashlib
import json
import re
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--flavor',choices=['full','source'],default='full',
                    help='full includes all processed matrices; source omits them and requires public-count recovery')
parser.add_argument('--release',default='',help='Optional safe release label such as Dec08; creates new archives and preserves prior releases')
args=parser.parse_args()
if args.release and not re.fullmatch(r'[A-Za-z0-9_-]{1,40}',args.release):parser.error('Release labels use only letters, digits, underscores and hyphens')
ARCHIVE_ROOT='Mosquito_Bloodmeal_Final'+('_'+args.release if args.release else '')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(2**20),b''):h.update(x)
    return h.hexdigest()
def include(p):
    r=p.relative_to(ROOT)
    if not p.is_file() or any(x in r.parts for x in ['.cache','.build','__pycache__','node_modules','.venv','exports','.git']):return False
    if any(x.startswith('.chart-data-') for x in r.parts):return False
    if p.is_symlink():raise ValueError('Archive cannot contain symbolic links: '+str(r))
    if r.parts[:3]==('data','source_audit','raw_counts'):return False
    if args.flavor=='source' and (r.parts[:2]==('data','processed') or p.suffix=='.h5ad'):return False
    if args.release:
        # Keep original scientific inputs/results as provenance, but avoid
        # exposing obsolete Nov29 reports and scripts as current deliverables.
        if r.parts[0]=='deliverables' and args.release.lower() not in p.name.lower():return False
        if r.as_posix()=='provenance/presentation_timing_and_script.json':return False
    if r.parts[:2]==('deliverables','build') or r.parts[:2]==('deliverables','render'):return False
    if p.name.startswith('SHA256SUMS') or p.name=='package_manifest.json':return False
    if p.name.startswith('report_preview_'):return False
    return True

if __name__=='__main__':
    out=ROOT/'exports';out.mkdir(exist_ok=True)
    target=out/f'{ARCHIVE_ROOT}_{args.flavor}.zip'
    if target.exists():raise FileExistsError('Preserving existing archive; choose a new --release label: '+str(target))
    subprocess.run([sys.executable,str(ROOT/'scripts/write_project_inventory.py')],check=True,cwd=ROOT)
    for relative in ['VALIDATION.json','EXTENSION_VALIDATION.json','provenance/PORTABLE_VALIDATION.json','provenance/FINAL_ANALYSIS_VALIDATION.json']:
        assert json.loads((ROOT/relative).read_text())['status']=='PASS',relative
    if args.release:
        assert json.loads((ROOT/'provenance/REVISION_VALIDATION.json').read_text())['status']=='PASS'
    if args.release=='Dec08':
        required=['Mosquito_Final_Presentation_Dec08.pptx','Mosquito_Final_Presentation_Dec08_Main8.pdf',
                  'Mosquito_Final_Report_Dec08.docx','Mosquito_Final_Report_Dec08.pdf','Mosquito_Final_Report_Dec08.html',
                  'PROJECT_GUIDE_ZH_Dec08.html','Presentation_Notes_6min_Dec08.txt']
        for name in required:
            path=ROOT/'deliverables'/name
            assert path.is_file() and path.stat().st_size>0,'Incomplete revision deliverable: '+name
    for p in list((ROOT/'scripts').glob('*.py'))+[ROOT/'run_all.py']:ast.parse(p.read_text())
    files=sorted(p for p in ROOT.rglob('*') if include(p))
    checks={p.relative_to(ROOT).as_posix():sha(p) for p in files}
    checksum=out/f'SHA256SUMS_{args.release}_{args.flavor}.txt' if args.release else (ROOT/'SHA256SUMS.txt' if args.flavor=='full' else out/'SHA256SUMS_source.txt')
    checksum.write_text(''.join(f'{h}  {n}\n' for n,h in checks.items()))
    with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in files:z.write(p,ARCHIVE_ROOT+'/'+p.relative_to(ROOT).as_posix())
        z.write(checksum,ARCHIVE_ROOT+'/SHA256SUMS.txt')
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None
        for n,h in checks.items():assert hashlib.sha256(z.read(ARCHIVE_ROOT+'/'+n)).hexdigest()==h,n
    record={'status':'PASS','flavor':args.flavor,'release':args.release or 'Nov29','archive':target.name,'bytes':target.stat().st_size,
            'sha256':sha(target),'payload_files':len(files)+1,'all_payload_hashes_verified':True,
            'processed_matrices_included':args.flavor=='full','raw_unfiltered_matrices_included':False,
            'fastq_realignment_included':False,'source_recovery_command':'python run_all.py --download'}
    manifest_name=f'package_manifest_{args.release}_{args.flavor}.json' if args.release else f'package_manifest_{args.flavor}.json'
    (out/manifest_name).write_text(json.dumps(record,indent=2))
    print(json.dumps(record,indent=2))
