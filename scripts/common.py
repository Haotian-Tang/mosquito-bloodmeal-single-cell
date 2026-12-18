from pathlib import Path
import os
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/matplotlib'))
os.environ.setdefault('NUMBA_CACHE_DIR', str(ROOT / '.cache/numba'))
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ.setdefault(k,'4')
import json, hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
SOURCE = ROOT/'data/source_audit'
PROCESSED = ROOT/'data/processed'
TABLES = ROOT/'results/tables'
FIGURES = ROOT/'results/figures'
for d in [PROCESSED,TABLES,FIGURES,ROOT/'provenance']:
    d.mkdir(exist_ok=True,parents=True)
SEED=42
SAMPLES = {'GSM8625521':('midgut',2,'M2'), 'GSM8625522':('midgut',7,'M10'),
           'GSM8625523':('fatbody',2,'F6'), 'GSM8625524':('fatbody',7,'F14')}
DAY_COLORS={'2dpbm':'#DC813A','7dpbm':'#187F89'}
plt.rcParams.update({'figure.dpi':130,'savefig.dpi':180,'font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
def savefig(name,fig=None):
    fig=fig or plt.gcf()
    fig.savefig(FIGURES/(name+'.png'),bbox_inches='tight')
    fig.savefig(FIGURES/(name+'.svg'),bbox_inches='tight')
    plt.close(fig)
def dump(name,obj):
    (TABLES/name).write_text(json.dumps(obj,indent=2,default=str))
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def load(tissue):
    import anndata as ad
    return ad.read_h5ad(PROCESSED/(tissue+'.h5ad'))
def effect(counts0,counts1):
    # CPM from summed observed counts. No dispersion, p-value or population inference.
    a=np.asarray(counts0).ravel().astype(float); b=np.asarray(counts1).ravel().astype(float)
    x=a/max(a.sum(),1)*1e6;y=b/max(b.sum(),1)*1e6
    return x,y,np.log2((y+1)/(x+1))
def short(s):
    return s.replace('Enterocyte_like_','EC-like ').replace('Enterocyte','EC').replace('Intestinal_stem_cell_enteroblast','ISC/EB').replace('Visceral_muscle_cell_','Muscle ').replace('Enteroendocrine_cell_','EE ').replace('Fat_body_Yolk_cell_','Yolk ').replace('Hemocyte_','Hemocyte ').replace('Trophocyte_','Trophocyte ').replace('_',' ')
