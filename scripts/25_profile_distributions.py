#!/usr/bin/env python3
"""Distributions in fixed exploratory G1/G2 labels within the Day-7 library.

Uses all Day-7 cells in those labels, including zero counts, with explicit raw
host-count normalization. No subtype validation or population inference.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
GENES = [("AAEL008658", "LRIM16"), ("AAEL019650", "NimB2"),
         ("AAEL015163", "Cuticle protein"), ("AAEL001704", "CPLCA3")]
STATES = ["G1", "G2"]
PROTOCOL = {
    "version": 1,
    "purpose": "Conventional distribution display for a same-library expression contrast, following exploratory granulocyte clustering",
    "input": "results/revision/granulocyte_exploratory_states.h5ad",
    "selection": "All original cells with day==7 and exploratory_state in G1/G2; include zero-count cells and all tails",
    "labels": "Keep original exploratory_state labels fixed. No new clustering or use of UMAP coordinates",
    "genes": [{"gene_id": gene, "label": label} for gene, label in GENES],
    "panel_selection": "Previous hemocyte reference genes plus the selected cuticle-associated markers; chosen after the exploratory state results, not a discovery-validation panel",
    "normalization": "CP10K = original integer selected-gene count / total integer host counts across all 19763 genes *10000; plot natural log1p(CP10K)",
    "violin": "Matplotlib Gaussian KDE, bw_method=0.3, 100 evaluation points; each violin normalized to the same maximum width, not scaled by cell count",
    "summary_overlay": "Black line is the 25th-to-75th percentile interval; white point is the median; quantiles computed on all cell log1p-CP10K values including zeros",
    "axes": "Independent vertical limits in each facet, identical log1p CP10K units; labels report group cell counts, with detection fractions retained in the source table",
    "verification": "Cell counts, linear CP10K means and detection fractions must match script 23 original Day7 G2-vs-G1 output; selected log1p values must agree with stored normalized X to float precision",
    "replication": "A single Day-7 pooled library; cells are subsamples, not biological replicates",
    "inference": "No p values, FDR, significance brackets, biological intervals, subtype validation, trajectory, or causal interpretation",
    "interpretation_limit": "Cuticle-associated transcripts and lower reference immune-marker means can reflect genuine expression, ambient RNA, co-isolation or unresolved mixtures. The display does not diagnose the source"
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-root", type=Path, default=ROOT)
    ap.add_argument("--output-root", type=Path, default=ROOT)
    args = ap.parse_args()
    src, final = args.input_root.resolve(), args.output_root.resolve()
    out, prov = final / "results/revision", final / "provenance"
    out.mkdir(parents=True, exist_ok=True); prov.mkdir(parents=True, exist_ok=True)
    proto = prov / "revision_profile_distributions_protocol.json"
    if proto.exists():
        assert json.loads(proto.read_text()) == PROTOCOL, "Version protocol before changing numerical choices."
    else:
        proto.write_text(json.dumps(PROTOCOL, indent=2) + "\n")
    h5 = src / PROTOCOL["input"]
    reference_path = src / "results/revision/granulocyte_day7_G2_vs_G1_summary.csv"
    a = ad.read_h5ad(h5)
    C = sparse.csr_matrix(a.layers["counts"])
    assert a.n_vars == 19763
    assert np.all(C.data >= 0) and np.all(C.data == np.floor(C.data))
    totals = np.asarray(C.sum(axis=1)).ravel().astype(np.int64)
    assert (totals > 0).all()
    label = a.obs.exploratory_state.astype(str).to_numpy()
    days = a.obs.day.to_numpy()
    mask = (days == 7) & np.isin(label, STATES)
    assert mask.sum() == 2554 and np.sum(mask & (label == "G1")) == 1464 and np.sum(mask & (label == "G2")) == 1090
    assert not np.any(mask & (days != 7))
    ids = [g for g, _ in GENES]
    indices = a.var_names.get_indexer(ids)
    assert (indices >= 0).all()
    raw = C[mask][:, indices].toarray().astype(np.int64)
    normalized = raw * (10000 / totals[mask, None])
    logged = np.log1p(normalized)
    stored = sparse.csr_matrix(a.X)[mask][:, indices].toarray()
    max_log_error = float(np.abs(stored - logged).max())
    assert max_log_error < 2e-6, max_log_error
    records = []
    for j, (gene, name) in enumerate(GENES):
        for i, cell in enumerate(a.obs_names[mask]):
            records.append({"cell_id": cell, "day": 7, "exploratory_state": label[mask][i], "gene_id": gene,
                            "source_label": name, "raw_gene_UMIs": int(raw[i,j]), "total_host_UMIs": int(totals[mask][i]),
                            "CP10K": float(normalized[i,j]), "log1p_CP10K": float(logged[i,j])})
    long = pd.DataFrame(records)
    long.to_csv(out / "granulocyte_day7_violin_expression.csv.gz", index=False)
    assert len(long) == 2554*4 and not long[["cell_id", "gene_id"]].duplicated().any()
    stats = []
    for gene, name in GENES:
        for state in STATES:
            z = long[(long.gene_id == gene) & (long.exploratory_state == state)]
            q25, median, q75 = np.quantile(z.log1p_CP10K, [.25, .5, .75])
            stats.append({"gene_id": gene, "label": name, "state": state, "n_cells": len(z),
                          "mean_CP10K": float(z.CP10K.mean()), "fraction_detected": float((z.raw_gene_UMIs>0).mean()),
                          "q25_log1p_CP10K": float(q25), "median_log1p_CP10K": float(median), "q75_log1p_CP10K": float(q75),
                          "minimum_log1p_CP10K": float(z.log1p_CP10K.min()), "maximum_log1p_CP10K": float(z.log1p_CP10K.max())})
    summary = pd.DataFrame(stats)
    summary.to_csv(out / "granulocyte_day7_violin_summary.csv", index=False)
    reference = pd.read_csv(reference_path).set_index("gene_id")
    errors, deterrors = [], []
    for _, row in summary.iterrows():
        r = reference.loc[row.gene_id]
        assert row.n_cells == r[f"n_{row.state}"]
        errors.append(abs(row.mean_CP10K - r[f"mean_CP10K_{row.state}"]))
        deterrors.append(abs(row.fraction_detected - r[f"fraction_detected_{row.state}"]))
    assert max(errors) < 1e-9, max(errors)
    assert max(deterrors) < 1e-12
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.spines.top": False,
                         "axes.spines.right": False, "svg.fonttype": "none"})
    # Match G1/G2 colors in script 23's tab10 state palette.
    palette = {"G1": plt.get_cmap("tab10")(1), "G2": plt.get_cmap("tab10")(2)}
    fig, axes = plt.subplots(1, 4, figsize=(12.3, 4.8))
    for ax, (gene, name) in zip(axes, GENES):
        values = [long[(long.gene_id==gene)&(long.exploratory_state==state)].log1p_CP10K.to_numpy() for state in STATES]
        v = ax.violinplot(values, positions=[1,2], widths=.78, showmeans=False, showmedians=False, showextrema=False,
                          bw_method=.3, points=100)
        labels = []
        for body, pos, state in zip(v["bodies"], [1,2], STATES):
            body.set_facecolor(palette[state]); body.set_edgecolor(palette[state]); body.set_alpha(.6)
            r = summary[(summary.gene_id==gene)&(summary.state==state)].iloc[0]
            ax.plot([pos,pos], [r.q25_log1p_CP10K,r.q75_log1p_CP10K], color="#263238", lw=3, zorder=5)
            ax.scatter(pos,r.median_log1p_CP10K,s=34,color="white",edgecolor="#263238",linewidth=.9,zorder=6)
            labels.append(f"{state}\nn={r.n_cells:,}")
        ax.set_xticks([1,2],labels,fontsize=10.5)
        ax.set_title(f"{name}\n{gene}",fontsize=13,pad=13)
        ax.set_xlim(.4,2.6)
        high = max(max(vv) for vv in values)
        ax.set_ylim(-.1,high*1.05+.1)
        ax.grid(axis="y",color="#E3E7E8",lw=.6);ax.set_axisbelow(True)
        ax.tick_params(axis="y",labelsize=11)
    axes[0].set_ylabel("log1p(CP10K)",fontsize=14)
    fig.tight_layout(w_pad=1.6,pad=.6)
    fig.savefig(out/"granulocyte_day7_gene_violins.png",dpi=240,bbox_inches="tight",facecolor="white")
    fig.savefig(out/"granulocyte_day7_gene_violins.svg",bbox_inches="tight",facecolor="white")
    plt.close(fig)
    result = {"status":"PASS","day":7,"states":{"G1":1464,"G2":1090},"genes":ids,"long_expression_rows":len(long),
              "source_X_log1p_max_absolute_error":max_log_error,"script23_linear_mean_max_absolute_error":float(max(errors)),
              "script23_detection_max_absolute_error":float(max(deterrors)),"all_cells_and_zero_counts_retained":True,
              "labels_refitted":False,"coordinates_used":False,"pvalues_computed":False,"validated_subtypes":False,
              "figure":"results/revision/granulocyte_day7_gene_violins.png",
              "caption":"Same-Day-7 G1/G2 distributions using all 1,464 and 1,090 cells. Expression is log1p of raw-count CP10K. White points show medians and black bars show interquartile ranges; zero counts and tails are retained. Each violin has equal maximum width; facets use separate vertical limits. G1/G2 are fixed exploratory labels from one pooled library, not independently validated subtypes.",
              "inputs":{str(p.relative_to(src)):sha(p) for p in [h5,reference_path]}}
    (prov/"revision_profile_distributions_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":
    main()
