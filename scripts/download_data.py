"""Download exactly the public inputs needed by this analysis (not FASTQ).

Uses frozen SHA-256 hashes for existing source inputs. A changed public atlas or
script is surfaced as an error, never silently substituted into an old analysis.
"""
from pathlib import Path
import concurrent.futures,hashlib,json,subprocess,zipfile,csv
ROOT=Path(__file__).resolve().parents[1]
manifest=json.loads((ROOT/'provenance/input_sources.json').read_text())
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def get(row):
    p=ROOT/row['path'];p.parent.mkdir(parents=True,exist_ok=True)
    if row.get('members') and all((ROOT/n).exists() and sha(ROOT/n)==h for n,h in row['members'].items()):
        return 'Published supplemental tables verified (archive download unnecessary)'
    if p.exists() and sha(p)==row['sha256']:return p.name+' verified'
    part=p.with_suffix(p.suffix+'.part')
    subprocess.run(['curl','-fLsS','--retry','2','--max-time','600',row['url'],'-o',str(part)],check=True)
    if row.get('members'):
        # Archive timestamps/compression may change; member content is authoritative.
        with zipfile.ZipFile(part) as archive:
            for n,h in row['members'].items():
                content=archive.read(Path(n).name)
                if hashlib.sha256(content).hexdigest()!=h:raise ValueError('Supplemental source table changed: '+n)
                target=ROOT/n;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(content)
        part.replace(p)
        return 'Published supplemental tables downloaded and verified'
    if sha(part)!=row['sha256']:
        raise ValueError(f'Source content changed: {row["url"]}. Keep previous outputs and audit the update.')
    part.replace(p)
    return p.name+' downloaded and verified'
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(get,manifest):print(result,flush=True)
    z=ROOT/'provenance/paper_supplements.zip'
    target=ROOT/'provenance/paper_supplements';target.mkdir(exist_ok=True)
    # Retain the table files required for annotation and gene sets.
    if z.exists():
        with zipfile.ZipFile(z) as archive:
            for n in ['mmc2.xlsx','mmc3.xlsx','mmc4.xlsx','mmc7.xlsx','mmc8.xlsx']:
                (target/n).write_bytes(archive.read(n))
    print('Ready. FASTQ alignment is not part of this count-matrix reanalysis.')
