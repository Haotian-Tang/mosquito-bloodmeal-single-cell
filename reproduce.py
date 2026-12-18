"""Reproduce reported calculations/figures or the optional count-level pipeline."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--mode',choices=['check','figures','fetch','analysis','atlas','report'],default='check')
p.add_argument('--list',action='store_true',help='Print commands without running them')
a=p.parse_args()
check=['scripts/verify_reported_results.py']
plans={
 'check':[check],
 'figures':[check,['scripts/53_prepare_report_figures.py']],
 'fetch':[['scripts/download_data.py']],
 'analysis':[['run_all.py','--mode','recover'],['scripts/36_prepare_story_figures.py'],
   ['scripts/41_prepare_expression_evidence.py'],['scripts/44_prepare_digestive_evidence.py'],
   ['scripts/53_prepare_report_figures.py'],check],
 'atlas':[['scripts/47_prepare_full_atlas_view.py'],['scripts/50_prepare_labeled_atlas.py'],
   ['scripts/53_prepare_report_figures.py'],check],
 'report':[check,['scripts/53_prepare_report_figures.py'],['scripts/55_build_cbio7102_report.py']],
}
if a.mode=='analysis' and not a.list:
 if not (ROOT/'data/source_audit/raw_counts').exists():
  p.error('Count-level analysis requires public input recovery first: python reproduce.py --mode fetch')
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS']:
 os.environ.setdefault(key,'4')
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/matplotlib'))
os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.cache/numba'))
for args in plans[a.mode]:
 print('python '+' '.join(args),flush=True)
 if not a.list:subprocess.run([sys.executable,*args],cwd=ROOT,check=True)
