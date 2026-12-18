#!/usr/bin/env python3
"""Descriptive same-Day-7 immune/cuticle gene associations and profile mixing.

No p values, biological intervals, causal attribution or novel-subtype claims.
Profile-adjusted rank correlation is not an additive covariance decomposition.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
for key in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMBA_NUM_THREADS"]:
    os.environ.setdefault(key,"4")
os.environ.setdefault("NUMBA_CACHE_DIR",str(ROOT/".cache/numba"))
os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".cache/revision_matplotlib"))
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

GENES=["AAEL019650","AAEL008658","AAEL015163","AAEL001704"]
NAMES={"AAEL019650":"NimB2","AAEL008658":"LRIM16","AAEL015163":"Cuticle AAEL015163","AAEL001704":"CPLCA3"}
PAIRS=[(i,j) for i in GENES[:2] for j in GENES[2:]]
SEEDS=[17,29,43,71,101]
MAIN=["Pooled Day 7","Within G1","Within G2","Profile-adjusted ranks"]
PROTOCOL={
    "version":1,
    "question":"Does pooling the observed Day-7 profiles amplify immune/cuticle anticorrelation compared with associations within or conditional on profile labels?",
    "timing":"Exploratory final revision after recovering a cuticle-associated profile already described by the source study; not preregistered",
    "source_novelty":"Vial et al. already describe Gra-Cut granulocytes with reduced granulocyte markers and higher cuticle transcripts (CPLCA3/CPF3/Ccp84A). This stage adds quantitative association sensitivity; it does not discover Gra-Cut or a new method",
    "source_paper":"https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/",
    "cells":"All 2554 Day-7 author-labelled granulocytes; fixed original G1=1464/G2=1090. Zeros retained; no selection on co-detection",
    "pairs":[{"immune_gene":a,"cuticle_gene":b} for a,b in PAIRS],
    "normalization":"Raw host counts to per-cell CP10K. Ranks use CP10K, with average ranks for ties; log1p would yield identical ranks",
    "pooled_and_within":"Pearson correlation of average expression ranks, equivalent to Spearman rho. Ranks are recomputed within each group for within-profile coefficients",
    "profile_adjusted":"Rank both genes across all Day-7 cells; regress each rank vector on intercept and G2 indicator by least squares; correlate the two residual vectors. This is not the average of the within-group rhos",
    "additional_depth_model":"A separate sensitivity adds the rank of original host UMI total to the state-indicator rank regressions; original total remains the covariate after molecular matching",
    "technical_draws":{"target":1000,"seeds":SEEDS,"method":"Exact multivariate hypergeometric over four selected gene counts plus all remaining host counts aggregated into a fifth category","labels":"Original labels fixed for all draws","bitstream":"New panel-specific draws, not claimed identical to prior full-gene draw bitstreams"},
    "leave_pair_gene_out":"Retain the original 1495-HVG mask except the four tested genes; recompute 20-PC PCA/15-neighbor graph/Leiden0.4 seed42 on all 3683 original log1p-CP10K granulocytes, no UMAP. Record actual removed HVGs, ARI, and coefficients conditional on the new Day-7 group indicators",
    "failure_policy":"If the optional leave-gene-out graph fails, retain the error and all primary coefficients rather than suppressing results",
    "interpretation":["Ranks contain many ties from zero counts.","CP10K fractions share a denominator and can create compositional dependence.","Profile labels are inferred from the same expression data; conditioning can remove genuine between-profile biology and is circular as regulatory validation.","Leaving four genes out reduces direct feature reuse but does not make the profile labels independent, because other genes remain correlated.","A weaker conditional coefficient is not a percent of correlation explained, causal mediation, or evidence of no regulation.","The source of RNA can include biological expression, ambient RNA, co-isolation, or unresolved cell identity."],
    "inference":{"pvalues":False,"FDR":False,"biological_intervals":False,"replicated_time_effect":False,"validated_subtypes":False,"causal_regulation":False},
    "rank_implementation":"https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.rankdata.html"
}

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):h.update(chunk)
    return h.hexdigest()

def correlation(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if np.std(x)==0 or np.std(y)==0:return np.nan
    return float(np.corrcoef(x,y)[0,1])

def rank_residuals(values,labels,depth=None):
    ranks=np.column_stack([rankdata(values[:,j],method="average") for j in range(values.shape[1])])
    unique=sorted(set(labels))
    columns=[np.ones(len(labels))]+[(labels==v).astype(float) for v in unique[1:]]
    if depth is not None:columns.append(rankdata(depth,method="average"))
    design=np.column_stack(columns)
    residual=ranks-design@np.linalg.lstsq(design,ranks,rcond=None)[0]
    return residual,design

def coefficients(values,labels,total,method,seed,other_labels=None):
    residual,_=rank_residuals(values,labels)
    depth_residual,_=rank_residuals(values,labels,total)
    other=None if other_labels is None else rank_residuals(values,other_labels)[0]
    records=[]
    for a,b in PAIRS:
        i,j=GENES.index(a),GENES.index(b)
        for name,mask in [("Pooled Day 7",np.ones(len(labels),bool)),("Within G1",labels=="G1"),("Within G2",labels=="G2")]:
            rho=correlation(rankdata(values[mask,i],method="average"),rankdata(values[mask,j],method="average"))
            records.append({"immune_gene":a,"cuticle_gene":b,"immune_label":NAMES[a],"cuticle_label":NAMES[b],
                            "metric":name,"method":method,"seed":seed,"n_cells":int(mask.sum()),"coefficient":rho})
        for name,r in [("Profile-adjusted ranks",residual),("Profile + original-depth adjusted ranks",depth_residual)]+([] if other is None else [("Leave-pair-gene-out profile-adjusted ranks",other)]):
            records.append({"immune_gene":a,"cuticle_gene":b,"immune_label":NAMES[a],"cuticle_label":NAMES[b],
                            "metric":name,"method":method,"seed":seed,"n_cells":len(labels),"coefficient":correlation(r[:,i],r[:,j])})
    return records

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-root",type=Path,default=ROOT)
    ap.add_argument("--output-root",type=Path,default=ROOT)
    ap.add_argument("--skip-feature-exclusion",action="store_true",help="Retain primary results and mark optional graph sensitivity skipped")
    args=ap.parse_args();src=args.input_root.resolve();final=args.output_root.resolve()
    out=final/"results/revision";prov=final/"provenance";out.mkdir(parents=True,exist_ok=True);prov.mkdir(parents=True,exist_ok=True)
    pp=prov/"revision_gene_association_protocol.json"
    if pp.exists():assert json.loads(pp.read_text())==PROTOCOL,"Version protocol before changing its scientific rules."
    else:pp.write_text(json.dumps(PROTOCOL,indent=2)+"\n")
    path=src/"results/revision/granulocyte_exploratory_states.h5ad";a=ad.read_h5ad(path)
    C=sparse.csr_matrix(a.layers["counts"]);alltotal=np.asarray(C.sum(axis=1)).ravel().astype(np.int64)
    mask=a.obs.day.to_numpy()==7;labels=a.obs.exploratory_state.astype(str).to_numpy()[mask]
    assert int(mask.sum())==2554 and dict(pd.Series(labels).value_counts())=={"G1":1464,"G2":1090}
    ix=a.var_names.get_indexer(GENES);assert (ix>=0).all()
    counts=C[mask][:,ix].toarray().astype(np.int64);total=alltotal[mask]
    assert (total>=1000).all() and (counts>=0).all()
    expr=counts*(10000/total[:,None])
    frame=pd.DataFrame({"cell_id":a.obs_names[mask],"day":7,"original_profile":labels,"original_host_UMIs":total})
    for j,gene in enumerate(GENES):frame[gene+"_raw_UMIs"]=counts[:,j];frame[gene+"_CP10K"]=expr[:,j]
    original=coefficients(expr,labels,total,"Original",0)
    # Save primary observations before the optional graph operation.
    pd.DataFrame(original).to_csv(out/"granulocyte_gene_association_original.csv",index=False)
    excluded={"status":"skipped" if args.skip_feature_exclusion else "pending","labels_inferred_from_same_data":True}
    other_labels=None
    if not args.skip_feature_exclusion:
        try:
            import scanpy as sc
            from sklearn.metrics import adjusted_rand_score
            b=a.copy();hvg=b.var.highly_variable.astype(bool).to_numpy(copy=True);removed=[g for g in GENES if hvg[b.var_names.get_loc(g)]]
            hvg[ix]=False;b.var["association_HVG"]=hvg
            sc.pp.pca(b,n_comps=20,mask_var="association_HVG",random_state=42,zero_center=True)
            sc.pp.neighbors(b,n_neighbors=15,n_pcs=20,random_state=42)
            sc.tl.leiden(b,resolution=.4,random_state=42,flavor="igraph",n_iterations=2,key_added="association_leave_out")
            all_other=b.obs.association_leave_out.astype(str).to_numpy();other_labels=all_other[mask]
            frame["leave_pair_gene_out_profile"]=other_labels
            excluded={"status":"complete","genes_excluded":GENES,"genes_that_were_original_HVGs":removed,
                      "HVG_count_after_exclusion":int(hvg.sum()),"all_cell_ARI_to_original":float(adjusted_rand_score(a.obs.exploratory_state,all_other)),
                      "Day7_ARI_to_original":float(adjusted_rand_score(labels,other_labels)),
                      "all_cell_cluster_counts":pd.Series(all_other).value_counts().to_dict(),
                      "Day7_cluster_counts":pd.Series(other_labels).value_counts().to_dict(),
                      "day_by_cluster":pd.crosstab(b.obs.association_leave_out,b.obs.day).to_dict(),
                      "labels_inferred_from_same_data":True,"interpretation":"Direct tested-gene feature exclusion, not independent biological validation"}
            pd.DataFrame({"cell_id":a.obs_names,"day":a.obs.day,"original_profile":a.obs.exploratory_state,"leave_pair_gene_out_profile":all_other}).to_csv(out/"granulocyte_gene_association_leave_out_labels.csv.gz",index=False)
        except Exception as exc:
            excluded={"status":"failed","error":f"{type(exc).__name__}: {exc}","labels_inferred_from_same_data":True}
    rows=coefficients(expr,labels,total,"Original",0,other_labels)
    categories=np.column_stack([counts,total-counts.sum(axis=1)]);assert (categories>=0).all()
    draw_sums=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        draw=np.vstack([rng.multivariate_hypergeometric(v,1000) for v in categories]);assert np.all(draw.sum(axis=1)==1000)
        draw_sums.append({"seed":seed,"min_total":int(draw.sum(axis=1).min()),"max_total":int(draw.sum(axis=1).max())})
        rows.extend(coefficients(draw[:,:4]*10.,labels,total,"Exact1000",seed,other_labels))
    results=pd.DataFrame(rows);assert np.isfinite(results.coefficient).all() and results.coefficient.between(-1,1).all()
    results.to_csv(out/"granulocyte_gene_association_coefficients.csv",index=False)
    frame.to_csv(out/"granulocyte_gene_association_cells.csv.gz",index=False)
    keys=["immune_gene","cuticle_gene","immune_label","cuticle_label","metric"]
    med=results[results.method=="Exact1000"].groupby(keys,as_index=False).agg(exact1000_median=("coefficient","median"),
                exact1000_min=("coefficient","min"),exact1000_max=("coefficient","max"),technical_draws=("seed","nunique"))
    base=results[results.method=="Original"].rename(columns={"coefficient":"original_coefficient"})
    summary=med.merge(base[keys+["original_coefficient","n_cells"]],on=keys,validate="one_to_one")
    summary.to_csv(out/"granulocyte_gene_association_summary.csv",index=False)
    chart_rows=[]
    for g,h in PAIRS:
        z=summary[(summary.immune_gene==g)&(summary.cuticle_gene==h)].set_index("metric")
        row={"pair_label":f"{NAMES[g]} / {NAMES[h]}","immune_gene":g,"cuticle_gene":h,
             "pooled_rho":z.loc["Pooled Day 7","original_coefficient"],
             "within_G1_rho":z.loc["Within G1","original_coefficient"],
             "within_G2_rho":z.loc["Within G2","original_coefficient"],
             "profile_adjusted_rank_correlation":z.loc["Profile-adjusted ranks","original_coefficient"],
             "exact1000_median_pooled_rho":z.loc["Pooled Day 7","exact1000_median"],
             "exact1000_median_profile_adjusted":z.loc["Profile-adjusted ranks","exact1000_median"],
             "profile_depth_adjusted_rank_correlation":z.loc["Profile + original-depth adjusted ranks","original_coefficient"]}
        if "Leave-pair-gene-out profile-adjusted ranks" in z.index:
            row["leave_pair_gene_out_adjusted_rank_correlation"]=z.loc["Leave-pair-gene-out profile-adjusted ranks","original_coefficient"]
            row["leave_four_genes_out_adjusted_r"]=z.loc["Leave-pair-gene-out profile-adjusted ranks","original_coefficient"]
            row["exact1000_median_leave_four_genes_out_adjusted_r"]=z.loc["Leave-pair-gene-out profile-adjusted ranks","exact1000_median"]
        chart_rows.append(row)
    pd.DataFrame(chart_rows).to_csv(out/"granulocyte_gene_association_wide.csv",index=False)
    # Check the fixed-state OLS implementation against direct state-centering.
    residual,design=rank_residuals(expr,labels)
    ranks=np.column_stack([rankdata(expr[:,j],method="average") for j in range(4)])
    centered=ranks.copy()
    for state in ["G1","G2"]:centered[labels==state]-=ranks[labels==state].mean(axis=0)
    residual_error=float(abs(residual-centered).max());assert residual_error<1e-9
    checks={"status":"PASS","Day7_cells":2554,"G1":1464,"G2":1090,"same_cells_all_draws":True,
            "rank_residual_vs_state_centering_max_error":residual_error,"all_coefficients_finite_in_unit_interval":True,
            "exact_depth_draw_totals":draw_sums,"pvalues_computed":False,"biological_intervals_computed":False,
            "leave_pair_gene_out_status":excluded["status"]}
    (prov/"revision_gene_association_checks.json").write_text(json.dumps(checks,indent=2)+"\n")
    (prov/"revision_gene_association_feature_exclusion.json").write_text(json.dumps(excluded,indent=2)+"\n")

    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,"axes.spines.right":False,"svg.fonttype":"none"})
    fig,ax=plt.subplots(figsize=(11.8,5.9))
    colors={"Pooled Day 7":"#A64F69","Within G1":"#F0A254","Within G2":"#58A36B","Profile-adjusted ranks":"#28758E"}
    for p,(g,h) in enumerate(PAIRS):
        for k,metric in enumerate(MAIN):
            r=summary[(summary.immune_gene==g)&(summary.cuticle_gene==h)&(summary.metric==metric)].iloc[0]
            y=p*1.5+(k-1.5)*.27
            ax.barh(y,r.original_coefficient,height=.22,color=colors[metric],alpha=.9)
            ax.scatter(r.exact1000_median,y,color="#172A31",marker="D",s=25,zorder=5)
            ax.annotate(f"{r.original_coefficient:+.2f}",(r.original_coefficient,y),xytext=(-5 if r.original_coefficient<0 else 5,0),textcoords="offset points",
                        ha="right" if r.original_coefficient<0 else "left",va="center",fontsize=9)
    ax.set_yticks(np.arange(4)*1.5,[f"{NAMES[g]} / {NAMES[h]}" for g,h in PAIRS],fontsize=11)
    ax.invert_yaxis();ax.axvline(0,color="#74858D",lw=.8)
    ax.set_xlim(-.56,.22);ax.set_xlabel("Descriptive rank correlation",fontsize=12)
    ax.grid(axis="x",color="#E3E7E8",lw=.6);ax.set_axisbelow(True)
    handles=[Line2D([0],[0],color=color,lw=7,label=metric) for metric,color in colors.items()]
    handles.append(Line2D([0],[0],color="none",marker="D",markerfacecolor="#172A31",markeredgecolor="none",markersize=6,label="1,000-UMI median"))
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.5,.965),ncol=3,frameon=False,fontsize=10)
    fig.suptitle("Pooled immune/cuticle anticorrelation weakens within expression profiles",fontsize=14,y=1.025)
    fig.text(.02,.01,"Bars: original coefficients. Diamonds: medians of five technical draws. Adjusted coefficients correlate pooled-rank residuals after G1/G2 indicators.\nSame Day-7 library and fixed data-derived labels. No p values, biological intervals, causal tradeoff or percent of correlation explained.",fontsize=8.7)
    fig.tight_layout(rect=[0,.07,1,.88])
    for suffix in ["png","svg"]:fig.savefig(out/f"granulocyte_gene_association_comparison.{suffix}",dpi=230,bbox_inches="tight",facecolor="white")
    plt.close(fig)
    # Two-panel report display connects the pooled points with the coefficient audit.
    fig,axes=plt.subplots(1,2,figsize=(12,5.3),gridspec_kw={"width_ratios":[1,1.25]})
    for state,color in [("G1",plt.get_cmap("tab10")(1)),("G2",plt.get_cmap("tab10")(2))]:
        m=labels==state
        axes[0].scatter(np.log1p(expr[m,0]),np.log1p(expr[m,2]),s=10,color=color,alpha=.35,linewidths=0,label=f"{state} (n={m.sum():,})",rasterized=True)
    pooled=summary[(summary.immune_gene=="AAEL019650")&(summary.cuticle_gene=="AAEL015163")&(summary.metric=="Pooled Day 7")].iloc[0]
    axes[0].text(.03,.96,f"All 2,554 Day-7 cells\nPooled Spearman ρ = {pooled.original_coefficient:.3f}",transform=axes[0].transAxes,va="top",fontsize=12,
                 bbox={"facecolor":"white","edgecolor":"none","alpha":.85,"pad":3})
    axes[0].set(xlabel="NimB2 log1p(CP10K)",ylabel="AAEL015163 log1p(CP10K)")
    axes[0].set_title("A  The pooled point cloud",fontsize=14,pad=13)
    axes[0].legend(frameon=False,fontsize=11,loc="lower left")
    axes[0].tick_params(labelsize=11)
    report_series=[("Pooled Day 7",-.23,"#A64F69"),("Profile-adjusted ranks",0.,"#28758E")]
    if excluded["status"]=="complete":report_series.append(("Leave-pair-gene-out profile-adjusted ranks",.23,"#B19B54"))
    for p,(g,h) in enumerate(PAIRS):
        for metric,delta,color in report_series:
            r=summary[(summary.immune_gene==g)&(summary.cuticle_gene==h)&(summary.metric==metric)].iloc[0]
            y=p+delta
            axes[1].barh(y,r.original_coefficient,height=.20,color=color,alpha=.9)
            axes[1].scatter(r.exact1000_median,y,color="#172A31",marker="D",s=28,zorder=5)
            axes[1].annotate(f"{r.original_coefficient:+.2f}",(r.original_coefficient,y),xytext=(-5 if r.original_coefficient<0 else 5,0),textcoords="offset points",
                             ha="right" if r.original_coefficient<0 else "left",va="center",fontsize=11)
    axes[1].set_yticks(range(4),[f"{NAMES[g]} /\n{NAMES[h]}" for g,h in PAIRS],fontsize=11)
    axes[1].invert_yaxis();axes[1].axvline(0,color="#74858D",lw=.8)
    axes[1].set_xlim(-.54,.14);axes[1].set_xlabel("Descriptive rank correlation",fontsize=12)
    axes[1].grid(axis="x",color="#E3E7E8",lw=.6);axes[1].set_axisbelow(True)
    axes[1].set_title("B  Before and after profile adjustment",fontsize=14,pad=13)
    handles=[Line2D([0],[0],color="#A64F69",lw=7,label="Pooled Spearman"),Line2D([0],[0],color="#28758E",lw=7,label="Original-profile adjustment")]
    if excluded["status"]=="complete":handles.append(Line2D([0],[0],color="#B19B54",lw=7,label="Adjustment after four-gene exclusion"))
    handles.append(Line2D([0],[0],color="none",marker="D",markerfacecolor="#172A31",markeredgecolor="none",markersize=6,label="1,000-UMI median"))
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,-.005),ncol=2,frameon=False,fontsize=11)
    fig.tight_layout(rect=[0,.13,1,1],w_pad=2.3)
    for suffix in ["png","svg"]:fig.savefig(out/f"granulocyte_gene_association_scatter_summary.{suffix}",dpi=230,bbox_inches="tight",facecolor="white")
    plt.close(fig)
    raw=summary[summary.metric.isin(MAIN)]
    interpretation=["All four pooled Day-7 coefficients are negative; within-profile coefficients and profile-adjusted rank coefficients are much closer to zero.",
                    "This is consistent with between-profile mixing contributing to the pooled pattern, not proof of a cell-intrinsic regulatory tradeoff.",
                    "No percentage of correlation explained is calculated. Conditional correlations do not add to a pooled Spearman coefficient.",
                    "The expression profiles and Gra-Cut-like pattern were already described in the source study; the contribution here is association sensitivity, not profile discovery."]
    if excluded["status"]=="complete":
        interpretation.append("Leaving the four tested genes out of graph features still attenuates the pooled negative associations, but conditional coefficients are more negative than with the original labels. The attenuation magnitude depends on the data-derived partition; associations cannot generally be described as vanishing.")
    result={"cells":2554,"profile_counts":{"G1":1464,"G2":1090},"primary_pair_results":raw.to_dict("records"),
            "additional_depth_adjustment":summary[summary.metric=="Profile + original-depth adjusted ranks"].to_dict("records"),
            "feature_exclusion":excluded,"feature_exclusion_coefficients":summary[summary.metric=="Leave-pair-gene-out profile-adjusted ranks"].to_dict("records"),
            "interpretation":interpretation,"limitations":PROTOCOL["interpretation"],"pvalues":False,"biological_validation":False,
            "figure":"results/revision/granulocyte_gene_association_scatter_summary.png",
            "supporting_figure":"results/revision/granulocyte_gene_association_comparison.png",
            "chart_table":"results/revision/granulocyte_gene_association_wide.csv","input_hashes":{str(path.relative_to(src)):sha(path)}}
    (prov/"revision_gene_association_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    lines=["# Same-Day-7 immune/cuticle association sensitivity","",PROTOCOL["question"],"",
           "| Pair | Pooled | Within G1 | Within G2 | Profile-adjusted |","|---|---:|---:|---:|---:|"]
    for g,h in PAIRS:
        z=summary[(summary.immune_gene==g)&(summary.cuticle_gene==h)].set_index("metric")
        lines.append("| "+f"{NAMES[g]} / {NAMES[h]} | "+" | ".join(f"{z.loc[m,'original_coefficient']:+.3f}" for m in MAIN)+" |")
    lines.extend([""]+["- "+x for x in interpretation]+["","## Feature-exclusion sensitivity", "",json.dumps(excluded,indent=2),"","Limitations: "+" ".join(PROTOCOL["interpretation"])])
    (prov/"revision_gene_association_summary.md").write_text("\n".join(lines)+"\n")
    print(summary[["immune_label","cuticle_label","metric","original_coefficient","exact1000_median"]].to_string(index=False),flush=True)
    print(json.dumps({"checks":checks,"feature_exclusion":excluded},indent=2),flush=True)


if __name__=="__main__":main()
