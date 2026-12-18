"""Directly annotate the saved fat-body UMAP; never refit or integrate it."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Ellipse
from matplotlib.colors import to_rgba
from matplotlib.text import Text

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/evidence_v8';OUT.mkdir(parents=True,exist_ok=True)
SOURCE=ROOT/'results/evidence_v7/fatbody_all_cells_umap.csv.gz'
COLORS={'Trophocytes':'#4C78A8','Yolk cells':'#9B9F17','Granulocytes':'#E17C34',
        'Oenocytoids':'#D62728','Oenocytes':'#B279A2','Epidermal cells':'#7A7A7A',
        'Muscle cells':'#56B4E9','Neuroendocrine cells':'#8C564B','Tracheoblasts':'#009E73'}

# Manual text positions are visual layout only. Targets snap to actual cells
# within the specified source group/day (and optional geometric subregion).
SPECS=[
 (7,'Oenocytoids',(-3.7,22.0),(.26,20.69),'left',None),
 (7,'Granulocytes',(-3.0,18.7),(-.33,18.01),'right',None),
 (7,'Trophocytes',(-5.8,14.8),(-1.68,12.19),'left',None),
 (7,'Neuroendocrine cells',(-7.9,10.5),(-2.72,8.17),'left',None),
 (7,'Yolk cells',(1.6,11.0),(-.68,8.43),'left',None),
 (7,'Epidermal cells',(-7.4,6.0),(-3.62,6.88),'left',None),
 (7,'Muscle cells',(-3.3,2.1),(-1.8,3.83),'right',None),
 (7,'Tracheoblasts',(-.3,3.0),(-.45,5.10),'left',None),
 (7,'Oenocytes',(1.0,-.6),(2.35,1.43),'left',None),
 (7,'Trophocytes',(-5.8,-.5),(-3.42,4.14),'left','lower'),
 (2,'Granulocytes',(6.5,18.4),(9.28,15.16),'left',None),
 (2,'Oenocytoids',(11.2,18.3),(10.17,16.94),'left',None),
 (2,'Neuroendocrine cells',(7.0,11.7),(9.10,10.09),'left',None),
 (2,'Yolk cells',(15.4,14.0),(12.91,11.01),'center',None),
 (2,'Tracheoblasts',(18.2,11.4),(12.54,9.09),'right',None),
 (2,'Trophocytes',(8.0,7.0),(12.04,8.79),'left','main'),
 (2,'Oenocytes',(18.3,9.0),(14.90,8.28),'right','right_island'),
 (2,'Epidermal cells',(18.3,6.5),(14.47,7.63),'right',None),
 (2,'Muscle cells',(17.9,3.7),(13.68,6.04),'right',None),
 (2,'Trophocytes',(11.5,-1.3),(8.98,.96),'left','lower'),
 (2,'Oenocytes',(6.6,-2.8),(6.52,-1.59),'left','lower'),
]

def nearest(df,group,day,anchor,scope=None):
    m=df.display_group.eq(group)&df.day.eq(day)
    if scope=='lower':m&=df.UMAP2.lt(6 if day==7 else 3)
    if scope=='main':m&=df.UMAP2.gt(5)
    if scope=='right_island':m&=df.UMAP1.gt(13)
    sub=df.loc[m]
    assert len(sub)>0,(group,day,scope)
    ix=((sub.UMAP1-anchor[0])**2+(sub.UMAP2-anchor[1])**2).idxmin()
    return df.loc[ix],len(sub)

def main():
    df=pd.read_csv(SOURCE)
    assert len(df)==27726 and df.cell_barcode.is_unique
    assert df.author_cell_type.nunique()==16 and df.display_group.nunique()==9
    assert df.day.value_counts().to_dict()=={7:14326,2:13400}
    xy=df[['UMAP1','UMAP2']].to_numpy();assert np.isfinite(xy).all()
    sorted_x=np.sort(xy[:,0]);gaps=np.diff(sorted_x);i=int(np.argmax(gaps))
    cut=float((sorted_x[i]+sorted_x[i+1])/2)
    region=np.where(xy[:,0]<cut,'left','right')
    contingency=pd.crosstab(region,df.day).reindex(index=['left','right'],columns=[2,7],fill_value=0)
    assert contingency.to_numpy().tolist()==[[1,14326],[13399,0]]
    assert all(df.groupby('day').UMAP1.median().sort_values().index==[7,2])
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':18.5,'svg.fonttype':'none'})
    fig=plt.figure(figsize=(13.9,7.7),facecolor='white')
    ax=fig.add_axes([.035,.07,.95,.89]);ax.set_xlim(-8.4,19.0);ax.set_ylim(-4.1,25.3)
    ix=np.random.default_rng(50).permutation(len(df))
    rgba=np.array([to_rgba(COLORS[g],.95 if g=='Granulocytes' else .74) for g in df.display_group])
    highlights=[]
    for day in [7,2]:
        sub=df[df.day.eq(day)&df.display_group.eq('Granulocytes')]
        v=sub[['UMAP1','UMAP2']].to_numpy()
        center0=np.median(v,axis=0)
        distance=np.sqrt(np.sum((v-center0)**2,axis=1))
        core=v[distance<=np.quantile(distance,.90)]
        lo,hi=np.quantile(core,[.01,.99],axis=0)
        center=(lo+hi)/2;width=(hi[0]-lo[0])*1.16;height=(hi[1]-lo[1])*1.30
        ax.add_patch(Ellipse(center,width,height,facecolor='#E17C34',alpha=.05,edgecolor='none',zorder=0))
        ax.add_patch(Ellipse(center,width,height,facecolor='none',edgecolor='#DC813A',linewidth=2.0,zorder=2))
        highlights.append({'day':day,'display_group':'Granulocytes','center':center.tolist(),
                           'width':float(width),'height':float(height),
                           'all_source_label_cells':len(v),'visual_core_cells':len(core),
                           'basis':'Nearest 90% of group/day cells to its median; 1–99% extent expanded for visual emphasis only. All source cells remain plotted. Not a classification boundary'})
    points=ax.scatter(xy[ix,0],xy[ix,1],c=rgba[ix],s=3.4,linewidths=0,rasterized=True,zorder=1)
    assert len(points.get_offsets())==27726 and len(np.unique(ix))==27726
    placements=[];texts=[]
    for n,(day,group,textxy,target,ha,scope) in enumerate(SPECS,1):
        row,n_eligible=nearest(df,group,day,target,scope)
        text=group.replace('Neuroendocrine cells','Neuroendocrine\ncells')
        gran=group=='Granulocytes';ink='#B45B18' if gran else '#173F5D'
        ann=ax.annotate(text,xy=(row.UMAP1,row.UMAP2),xytext=textxy,ha=ha,va='center',
             fontsize=20.5 if gran else 18.5,fontweight='bold' if gran else 'normal',color=ink,
             arrowprops={'arrowstyle':'-','color':COLORS[group],'lw':1.25,'shrinkA':5,'shrinkB':2,
                         'connectionstyle':'arc3,rad=0'},zorder=5)
        ann.set_path_effects([pe.withStroke(linewidth=4.5,foreground='white')])
        texts.append(ann)
        placements.append({'label_id':n,'display_group':group,'day':day,'text':group,
            'text_x':textxy[0],'text_y':textxy[1],'target_x':float(row.UMAP1),'target_y':float(row.UMAP2),
            'target_cell_barcode':row.cell_barcode,'source_author_label':row.author_cell_type,
            'target_scope':scope or 'group/day','eligible_source_cells':n_eligible,
            'ha':ha,'font_size_points':20.5 if gran else 18.5})
    # Day headings describe dominant regions, not an exclusive point assignment.
    for x,text in [(-1.9,'Predominantly Day 7'),(11.7,'Predominantly Day 2')]:
        ax.text(x,24.3,text,ha='center',va='center',fontsize=21.5,fontweight='bold',color='#164678',
                path_effects=[pe.withStroke(linewidth=4,foreground='white')])
    ax.set_xticks([]);ax.set_yticks([])
    ax.set_xlabel('UMAP 1',fontsize=17,labelpad=2);ax.set_ylabel('UMAP 2',fontsize=17,labelpad=0)
    for side in ['top','right']:ax.spines[side].set_visible(False)
    for side in ['left','bottom']:ax.spines[side].set_color('#9AAAB4');ax.spines[side].set_linewidth(.7)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    # Text-only extents exclude the leader lines. Record any collisions rather
    # than silently dropping a class label or moving data coordinates.
    boxes=[Text.get_window_extent(t,renderer) for t in texts]
    collisions=[]
    for i,a in enumerate(boxes):
        for j,b in enumerate(boxes[:i]):
            if a.overlaps(b):collisions.append([i+1,j+1])
    for ext in ['png','svg']:fig.savefig(OUT/f'fatbody_labeled_by_day.{ext}',dpi=180,facecolor='white')
    fig.savefig(OUT/'fatbody_labeled_by_day_slide780.png',dpi=780/13.9,facecolor='white')
    plt.close(fig)
    pd.DataFrame(placements).to_csv(OUT/'fatbody_label_placement_audit.csv',index=False)
    # Proof companion: same point order and coordinates, colored only by day.
    fig,ax=plt.subplots(figsize=(13.9,7.7),facecolor='white')
    c=np.where(df.day.to_numpy()==7,'#187F89','#6B78AB')
    p=ax.scatter(xy[ix,0],xy[ix,1],c=c[ix],s=3.4,alpha=.8,linewidths=0,rasterized=True)
    assert len(p.get_offsets())==27726
    ax.set_xlim(-8.4,19);ax.set_ylim(-4.1,25.3);ax.set_xticks([]);ax.set_yticks([])
    for x,text in [(-1.9,'Predominantly Day 7'),(11.7,'Predominantly Day 2')]:ax.text(x,24.3,text,ha='center',fontsize=21.5,fontweight='bold',color='#164678')
    ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2')
    for ext in ['png','svg']:fig.savefig(OUT/f'fatbody_color_by_day_proof.{ext}',dpi=180,facecolor='white')
    plt.close(fig)
    record={'status':'PASS','input':{'path':SOURCE.relative_to(ROOT).as_posix(),'sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
      'n_plotted_cells':27726,'original_labels':16,'display_groups':9,'all_cells_plotted_once':True,
      'embedding_recomputed':False,'embedding_integrated':False,'coordinates_changed':False,
      'day_counts':{'2':13400,'7':14326},'drawing_order_seed':50,
      'region_orientation':{'left':'Predominantly Day 7','right':'Predominantly Day 2','cut_UMAP1':cut,
          'left_counts':{'Day2':1,'Day7':14326},'right_counts':{'Day2':13399,'Day7':0},
          'left_Day2_exception':df.loc[(region=='left')&df.day.eq(2)].to_dict('records')},
      'label_targets':placements,'all_nine_groups_labeled':set(p['display_group'] for p in placements)==set(COLORS),
      'all_group_day_combinations_labeled':len({(p['display_group'],p['day']) for p in placements})==18,
      'granulocyte_highlights':highlights,'label_box_overlaps':collisions,
      'leader_targets_are_actual_saved_cells':True,'labels_describe_source_display_groups_not_new_clusters':True,
      'figures':{'main':'results/evidence_v8/fatbody_labeled_by_day.png','svg':'results/evidence_v8/fatbody_labeled_by_day.svg',
          'slide_size_preview':'results/evidence_v8/fatbody_labeled_by_day_slide780.png','day_proof':'results/evidence_v8/fatbody_color_by_day_proof.png'},
      'limitations':['Day and library are inseparable in this design.','Predominant-region headings allow the one Day2 left-region exception.',
          'Nine display groups summarize 16 source annotations; labels do not define new clusters.',
          'Orange outlines are visual emphasis of central granulocyte lobes, not a subtype or gating boundary.']}
    assert record['all_nine_groups_labeled'] and record['all_group_day_combinations_labeled']
    (ROOT/'provenance/atlas_v8_label_audit.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'status':'PASS','plotted_cells':len(df),'label_count':len(placements),'text_overlaps':collisions,'orientation':record['region_orientation']},indent=2))

if __name__=='__main__':main()
