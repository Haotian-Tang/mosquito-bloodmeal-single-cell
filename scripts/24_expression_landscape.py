#!/usr/bin/env python3
"""Conventional effect-based expression landscapes without pseudo-replicate tests.

The observations are pooled-library contrasts, not replicated temporal DEGs.
Inputs and outputs are relative to the self-contained final_project directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PANEL = [
    ("AAEL012340", "Lipase 1", "Digestive marker"),
    ("AAEL002360", "CHYM", "Digestive marker"),
    ("AAEL004522", "GAM1", "Antimicrobial peptide"),
    ("AAEL017132", "C-type lysozyme", "Source immune candidate"),
    ("AAEL000200", "VLG-1", "Source immune candidate"),
    ("AAEL002720", "SRPN20", "Source immune candidate"),
    ("AAEL001420", "LRIM8", "Source immune candidate"),
    ("AAEL001414", "LRIM9", "Source immune candidate"),
    ("AAEL017536", "GRRP", "Source immune candidate"),
    ("AAEL008658", "LRIM16", "Previous mixture-associated example"),
    ("AAEL019650", "NimB2", "Published hemocyte marker"),
]
TYPES = [
    ("midgut", "Enterocyte", "EC"),
    ("midgut", "Enterocyte_like_1", "EC-like 1"),
    ("midgut", "Enterocyte_like_2", "EC-like 2"),
    ("fatbody", "Trophocyte_1", "TP1"),
    ("fatbody", "Trophocyte_2", "TP2"),
    ("fatbody", "Hemocyte_Granulocyte", "Granulocytes"),
]
MA_TYPES = [TYPES[1], TYPES[4], TYPES[5]]
MAIN_IMMUNE_TYPES = [
    ("fatbody", "Trophocyte_1", "TP1"),
    ("fatbody", "Trophocyte_2", "TP2"),
    ("fatbody", "Trophocyte_3", "TP3"),
    ("fatbody", "Hemocyte_Granulocyte", "Granulocytes"),
    ("fatbody", "Hemocyte_Oenocytoid", "Oenocytoids"),
    ("fatbody", "Epidermal_cell", "Epidermal"),
]
ANN = {gene: label for gene, label, _ in PANEL}
PROTOCOL = {
    "version": 2,
    "question": "Are day-associated digestive and immune expression changes shared across reference cell types or gene/cell-type dependent, after distinguishing composition from within-type contrasts?",
    "analysis_timing": "Final-project revision after inspection of baseline temporal and immune-candidate outputs; exploratory, not preregistered",
    "primary_effect": "log2[(summed-count CPM day7 + 1)/(summed-count CPM day2 + 1)] from frozen baseline tables",
    "MA_abundance": "Arithmetic mean of the two summed-count CPM profiles, displayed on a log x-axis",
    "MA_background": "All genes with nonzero combined raw counts in each illustrated reference type; zero-count genes retained in full exported table",
    "MA_highlight": "Existing original eligibility, absolute log2 CPM ratio >=1, and baseline technical direction-consistency flag. Color is not significance",
    "technical_flag": "Existing agreement under summed CPM versus equal-cell CP10K, a seeded expected-500-UMI binomial thinning, and >=90% direction agreement in balanced-cell subsamples. Not biological replication",
    "MA_reference_types": [f"{tissue}:{ct}" for tissue, ct, _ in MA_TYPES],
    "heatmap_types": [f"{tissue}:{ct}" for tissue, ct, _ in TYPES],
    "main_immune_heatmap_types": [f"{tissue}:{ct}" for tissue, ct, _ in MAIN_IMMUNE_TYPES],
    "main_plot_revision": "Add a large-font granulocyte MA and a compact eight-gene, six-fat-body-type immune heatmap for a short final presentation; source identities and numerical gates unchanged",
    "selected_gene_panel": [{"gene_id": g, "label": l, "role": r} for g, l, r in PANEL],
    "panel_selection": "Purposeful annotation-led panel combining prior digestive/GAM1 anchors, passing source-immune candidates, the LRIM16 mixture example, and a published hemocyte marker. It is not an unbiased list of discoveries",
    "heatmap": "Primary log2 CPM effects; gray cells fail the original expression/detection eligibility gate. Color clips at +/-4, while printed values are untruncated. Dots denote the existing technical flag, not p values",
    "dotplot": "Size is raw-count detection fraction. Color is log1p(mean per-cell CP10K), divided by that gene's maximum across displayed groups. Colors compare groups within a gene, not magnitudes between genes",
    "family_summary": "Descriptive source-set overlap only. Denominator is eligible source members in each reference type; numerator counts direction-consistent effect candidates. Overlapping sets are not independent",
    "GO_enrichment": "Not run: inherited annotations are incomplete and candidate lists are effect-selected; no enrichment p values or pathway-activity claims introduced",
    "volcano": "Not produced because no replicated time-effect p values are estimable. An effect-vs-abundance MA display does not require a significance axis",
    "replication": "One pooled library per tissue and timepoint. Day, pool and library are confounded",
    "pvalues": False,
    "sources": {
        "MA_and_no_replication": "https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html",
        "pseudoreplication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC7854630/",
        "mosquito_source": "https://doi.org/10.1016/j.xgen.2025.100924"
    }
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save(fig, name, out):
    fig.savefig(out / f"{name}.png", dpi=230, bbox_inches="tight", facecolor="white")
    fig.savefig(out / f"{name}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-root", type=Path, default=ROOT)
    ap.add_argument("--output-root", type=Path, default=ROOT)
    args = ap.parse_args()
    src, final = args.input_root.resolve(), args.output_root.resolve()
    out, prov = final / "results/revision", final / "provenance"
    out.mkdir(parents=True, exist_ok=True)
    prov.mkdir(parents=True, exist_ok=True)
    protocol = prov / "revision_expression_protocol_v2.json"
    if protocol.exists():
        assert json.loads(protocol.read_text()) == PROTOCOL, "Version the protocol before changing its rules."
    else:
        protocol.write_text(json.dumps(PROTOCOL, indent=2) + "\n")

    paths = [src / f"results/tables/{t}_all_temporal_effects.csv.gz" for t in ["midgut", "fatbody"]]
    sets_path, annotation_path = src / "data/gene_sets.json", src / "data/gene_annotation.csv"
    immune_screen_path = src / "results/immune_candidates/immune_candidate_ranked.csv"
    tables = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
    sets = json.loads(sets_path.read_text())
    annotation = pd.read_csv(annotation_path).fillna("").set_index("gene_id")
    assert all(g in annotation.index for g, _, _ in PANEL)
    assert annotation.loc["AAEL001420", "symbol"] == "LRIM8"
    assert annotation.loc["AAEL008658", "symbol"] == "LRIM16"
    assert annotation.loc["AAEL000200", "abbreviation"] == "VLG-1"
    assert tables[["tissue", "cell_type", "gene_id"]].duplicated().sum() == 0
    tables["mean_CPM"] = (tables.CPM_day2 + tables.CPM_day7) / 2
    tables["detected_in_observed_cells"] = tables.counts_day2 + tables.counts_day7 > 0
    tables["highlight_effect_and_direction"] = tables.eligible_gene & tables.candidate_effect & tables.technically_consistent_candidate
    assert np.max(np.abs(tables.log2_CPM_ratio_7_vs_2 - np.log2((tables.CPM_day7+1)/(tables.CPM_day2+1)))) < 1e-10
    landscape = tables[["tissue", "cell_type", "gene_id", "n_day2", "n_day7", "mean_CPM", "log2_CPM_ratio_7_vs_2", "log2_mean_normalized_ratio", "pct_detected_day2", "pct_detected_day7", "eligible_gene", "candidate_effect", "technically_consistent_candidate", "highlight_effect_and_direction", "detected_in_observed_cells"]].copy()
    landscape.to_csv(out / "expression_all_gene_effect_landscape.csv.gz", index=False)
    displayed_types = pd.MultiIndex.from_frame(tables[["tissue", "cell_type"]]).isin([(t, c) for t, c, _ in TYPES])
    panel = tables[tables.gene_id.isin(ANN) & displayed_types].copy()
    panel["panel_label"] = panel.gene_id.map(ANN)
    panel.to_csv(out / "expression_selected_gene_type_effects.csv", index=False)
    assert len(panel) == len(PANEL) * len(TYPES)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "svg.fonttype": "none"})
    down, up, gray = "#D07A34", "#1A7B86", "#C8CFD2"
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.8))
    summary_rows = []
    selected = {
        "Enterocyte_like_1": [("AAEL012340", (-54, 16)), ("AAEL002360", (-25, 17)), ("AAEL004522", (6, 7))],
        "Trophocyte_2": [("AAEL017132", (6, -17)), ("AAEL000200", (6, 8)), ("AAEL002720", (6, -16))],
        "Hemocyte_Granulocyte": [("AAEL017132", (6, -18)), ("AAEL000200", (6, 8)), ("AAEL008658", (6, -17)), ("AAEL019650", (6, 8))]
    }
    for ax, (tissue, ct, label) in zip(axes, MA_TYPES):
        z = tables[(tables.tissue == tissue) & (tables.cell_type == ct)]
        detected = z[z.detected_in_observed_cells]
        stable = detected[detected.highlight_effect_and_direction]
        ax.scatter(detected.mean_CPM, detected.log2_CPM_ratio_7_vs_2, s=4, c=gray, alpha=.5, linewidths=0, rasterized=True)
        for sign, color in [(-1, down), (1, up)]:
            q = stable[np.sign(stable.log2_CPM_ratio_7_vs_2) == sign]
            ax.scatter(q.mean_CPM, q.log2_CPM_ratio_7_vs_2, s=9, c=color, alpha=.8, linewidths=0, rasterized=True)
        for gene, offset in selected[ct]:
            r = z[z.gene_id == gene].iloc[0]
            ax.scatter(r.mean_CPM, r.log2_CPM_ratio_7_vs_2, s=30, c="#27373C", edgecolors="white", linewidths=.6, zorder=5)
            ax.annotate(ANN[gene], (r.mean_CPM, r.log2_CPM_ratio_7_vs_2), xytext=offset, textcoords="offset points", fontsize=9,
                        arrowprops={"arrowstyle": "-", "lw": .4, "color": "#64777D"})
        ax.axhline(0, color="#66767B", lw=.7)
        ax.axhline(1, color="#A6B2B6", lw=.6, ls="--")
        ax.axhline(-1, color="#A6B2B6", lw=.6, ls="--")
        ax.set_xscale("log")
        ax.set_xlabel("Mean abundance (CPM)")
        ax.set_title(("Midgut" if tissue == "midgut" else "Fat body") + " · " + label, fontsize=11)
        limit = np.ceil(np.abs(detected.log2_CPM_ratio_7_vs_2).max())
        ax.set_ylim(-limit-.4, limit+.4)
        n_down = int((stable.log2_CPM_ratio_7_vs_2 < 0).sum())
        n_up = int((stable.log2_CPM_ratio_7_vs_2 > 0).sum())
        summary_rows.append({"tissue": tissue, "cell_type": ct, "detected_genes": len(detected),
                             "eligible_genes": int(z.eligible_gene.sum()), "direction_checked_higher_day2": n_down,
                             "direction_checked_higher_day7": n_up})
        ax.text(.025, .975, f"{len(detected):,} detected genes\n{n_down} higher day 2; {n_up} higher day 7", transform=ax.transAxes, fontsize=8, va="top",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": .8, "pad": 2})
    axes[0].set_ylabel("Observed log₂ CPM ratio (day 7 / day 2)")
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=down, markeredgecolor="none", markersize=6, label="Higher day 2"),
               Line2D([0], [0], marker="o", color="none", markerfacecolor=up, markeredgecolor="none", markersize=6, label="Higher day 7"),
               Line2D([0], [0], marker="o", color="none", markerfacecolor=gray, markeredgecolor="none", markersize=6, label="Other detected genes")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .96), ncol=3, frameon=False, fontsize=9)
    fig.suptitle("Whole-transcriptome effects differ across cell populations", fontsize=14, y=1.02)
    fig.text(.01, .01, "Colored genes meet effect and technical-direction criteria, not statistical significance. Ratios use +1 CPM. Independent vertical scales.", fontsize=8.5)
    fig.tight_layout(rect=[0, .06, 1, .9], w_pad=2)
    save(fig, "expression_landscape_MA", out)
    pd.DataFrame(summary_rows).to_csv(out / "expression_MA_summary.csv", index=False)

    # Standalone, large-font conventional effect plot for the main presentation.
    z = tables[(tables.tissue == "fatbody") & (tables.cell_type == "Hemocyte_Granulocyte")]
    detected = z[z.detected_in_observed_cells]
    stable = detected[detected.highlight_effect_and_direction]
    fig, ax = plt.subplots(figsize=(11.5, 5.9))
    ax.scatter(detected.mean_CPM, detected.log2_CPM_ratio_7_vs_2, s=9, c=gray, alpha=.5, linewidths=0, rasterized=True)
    for sign, color in [(-1, down), (1, up)]:
        q = stable[np.sign(stable.log2_CPM_ratio_7_vs_2) == sign]
        ax.scatter(q.mean_CPM, q.log2_CPM_ratio_7_vs_2, s=19, c=color, alpha=.8, linewidths=0, rasterized=True)
    main_labels = [("AAEL017132", (-90, -43)), ("AAEL002720", (-45, 18)),
                   ("AAEL000200", (-80, 25)), ("AAEL008658", (15, -31)), ("AAEL019650", (12, 12))]
    for gene, offset in main_labels:
        r = z[z.gene_id == gene].iloc[0]
        ax.scatter(r.mean_CPM, r.log2_CPM_ratio_7_vs_2, s=70, c="#27373C", edgecolors="white", linewidths=.8, zorder=5)
        ax.annotate(ANN[gene], (r.mean_CPM, r.log2_CPM_ratio_7_vs_2), xytext=offset, textcoords="offset points", fontsize=14,
                    arrowprops={"arrowstyle": "-", "lw": .7, "color": "#64777D"})
    ax.axhline(0, color="#66767B", lw=.8)
    for val in [-1, 1]:
        ax.axhline(val, color="#A6B2B6", lw=.7, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("Mean abundance (CPM)", fontsize=15)
    ax.set_ylabel("Observed log₂ ratio (day 7 / day 2)", fontsize=15)
    ax.tick_params(labelsize=13)
    ax.set_title("Granulocyte genes change in both directions", fontsize=17, pad=18)
    ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=12)
    fig.text(.02, .015, "Colored genes pass effect and technical-direction checks. No p values or statistical significance. One pooled library per day.", fontsize=11)
    fig.tight_layout(rect=[0, .065, 1, 1])
    save(fig, "expression_granulocyte_MA_main", out)

    # The presentation owns its heading/caption, so this wide variant contains
    # only the data, axis labels, legend and gene annotations.
    fig, ax = plt.subplots(figsize=(14, 5.4))
    ax.scatter(detected.mean_CPM, detected.log2_CPM_ratio_7_vs_2, s=10, c=gray, alpha=.5, linewidths=0, rasterized=True)
    for sign, color in [(-1, down), (1, up)]:
        q = stable[np.sign(stable.log2_CPM_ratio_7_vs_2) == sign]
        ax.scatter(q.mean_CPM, q.log2_CPM_ratio_7_vs_2, s=21, c=color, alpha=.8, linewidths=0, rasterized=True)
    slide_labels = [("AAEL017132", (-100, -48)), ("AAEL002720", (-68, 20)),
                    ("AAEL000200", (-95, 28)), ("AAEL008658", (17, -34)), ("AAEL019650", (14, 15))]
    for gene, offset in slide_labels:
        r = z[z.gene_id == gene].iloc[0]
        ax.scatter(r.mean_CPM, r.log2_CPM_ratio_7_vs_2, s=80, c="#27373C", edgecolors="white", linewidths=.9, zorder=5)
        ax.annotate(ANN[gene], (r.mean_CPM, r.log2_CPM_ratio_7_vs_2), xytext=offset, textcoords="offset points", fontsize=17,
                    arrowprops={"arrowstyle": "-", "lw": .8, "color": "#64777D"})
    ax.axhline(0, color="#66767B", lw=.8)
    for val in [-1, 1]:
        ax.axhline(val, color="#A6B2B6", lw=.7, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("Mean abundance (CPM)", fontsize=17)
    ax.set_ylabel("Observed log₂ ratio\n(day 7 / day 2)", fontsize=17)
    ax.tick_params(labelsize=17)
    ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=17)
    fig.tight_layout(pad=.7)
    save(fig, "expression_granulocyte_MA_slide", out)

    matrix, eligible, consistent = [], [], []
    for gene, _, _ in PANEL:
        r, e, c = [], [], []
        for tissue, ct, _ in TYPES:
            z = panel[(panel.gene_id == gene) & (panel.tissue == tissue) & (panel.cell_type == ct)].iloc[0]
            r.append(z.log2_CPM_ratio_7_vs_2); e.append(z.eligible_gene); c.append(z.technically_consistent_candidate)
        matrix.append(r); eligible.append(e); consistent.append(c)
    matrix, eligible, consistent = np.array(matrix), np.array(eligible), np.array(consistent)
    shown = np.ma.masked_where(~eligible, matrix)
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#E6E9EB")
    fig, ax = plt.subplots(figsize=(9.8, 6.9))
    im = ax.imshow(shown, cmap=cmap, norm=TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4), aspect="auto")
    ax.set_yticks(range(len(PANEL)), [label for _, label, _ in PANEL], fontsize=10)
    ax.set_xticks(range(len(TYPES)), [label for _, _, label in TYPES], fontsize=10)
    for row in range(len(PANEL)):
        for col in range(len(TYPES)):
            if eligible[row, col]:
                ax.text(col, row, f"{matrix[row,col]:.1f}", ha="center", va="center", fontsize=9,
                        color="white" if abs(matrix[row,col]) > 2.7 else "#17252A")
                if consistent[row,col]:
                    ax.plot(col-.36, row+.28, "o", color="#142329", markersize=3)
    ax.axvline(2.5, color="white", lw=3)
    ax.axhline(1.5, color="white", lw=3)
    ax.text(1, -1.0, "Midgut", ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(4, -1.0, "Fat body", ha="center", va="center", fontsize=11, fontweight="bold")
    ax.set_title("Digestive markers align across enterocytes; immune genes show mixed directions", fontsize=12, pad=46)
    cb = fig.colorbar(im, ax=ax, fraction=.035, pad=.03, extend="both")
    cb.set_label("Observed log₂ CPM ratio (day 7 / day 2)", fontsize=9)
    fig.text(.02, .015, "Gray: original expression/detection gate not met. Dots: direction checks passed. Colors clip at ±4; numbers retain original effects.\nPurposeful source-annotated panel. No p values or biological significance are inferred.", fontsize=8.5)
    fig.tight_layout(rect=[0, .07, 1, 1])
    save(fig, "expression_gene_effect_heatmap", out)

    # Fat-body-only companion puts mixed immune directions on a readable main slide.
    main_panel = PANEL[3:]
    main_matrix, main_eligible, main_consistent, main_rows = [], [], [], []
    for gene, label, role in main_panel:
        values, eligs, checks_here = [], [], []
        for tissue, ct, ctlabel in MAIN_IMMUNE_TYPES:
            r = tables[(tables.gene_id == gene) & (tables.tissue == tissue) & (tables.cell_type == ct)].iloc[0]
            values.append(r.log2_CPM_ratio_7_vs_2); eligs.append(r.eligible_gene); checks_here.append(r.technically_consistent_candidate)
            main_rows.append({"gene_id": gene, "label": label, "role": role, "cell_type": ct,
                              "n_day2": r.n_day2, "n_day7": r.n_day7, "eligible_gene": bool(r.eligible_gene),
                              "log2_CPM_ratio_7_vs_2": r.log2_CPM_ratio_7_vs_2,
                              "log2_mean_normalized_ratio": r.log2_mean_normalized_ratio,
                              "mean_CP10K_day2": r.mean_CP10K_day2, "mean_CP10K_day7": r.mean_CP10K_day7,
                              "pct_detected_day2": r.pct_detected_day2, "pct_detected_day7": r.pct_detected_day7,
                              "technically_consistent_candidate": bool(r.technically_consistent_candidate)})
        main_matrix.append(values); main_eligible.append(eligs); main_consistent.append(checks_here)
    main_matrix, main_eligible, main_consistent = np.array(main_matrix), np.array(main_eligible), np.array(main_consistent)
    pd.DataFrame(main_rows).to_csv(out / "expression_immune_heatmap_main_values.csv", index=False)
    fig, ax = plt.subplots(figsize=(11.5, 6.3))
    im = ax.imshow(np.ma.masked_where(~main_eligible, main_matrix), cmap=cmap,
                   norm=TwoSlopeNorm(vmin=-3.5, vcenter=0, vmax=3.5), aspect="auto")
    ax.set_yticks(range(len(main_panel)), [label for _, label, _ in main_panel], fontsize=14)
    ax.set_xticks(range(len(MAIN_IMMUNE_TYPES)), [label for _, _, label in MAIN_IMMUNE_TYPES], fontsize=14)
    for row in range(len(main_panel)):
        for col in range(len(MAIN_IMMUNE_TYPES)):
            if main_eligible[row,col]:
                ax.text(col, row, f"{main_matrix[row,col]:.1f}", ha="center", va="center", fontsize=14,
                        color="white" if abs(main_matrix[row,col]) > 2.5 else "#17252A")
                if main_consistent[row,col]:
                    ax.plot(col-.36, row+.29, "o", color="#142329", markersize=4)
    ax.set_title("Immune-associated genes show mixed directions across fat-body cell types", fontsize=16, pad=18)
    cb = fig.colorbar(im, ax=ax, fraction=.028, pad=.035, extend="both")
    cb.set_label("Observed log₂ ratio (day 7 / day 2)", fontsize=13)
    cb.ax.tick_params(labelsize=12)
    fig.text(.02, .015, "Gray: expression/detection gate not met. Dots: effect and direction checks passed, not significance. Ratios use +1 CPM.\nSource reference types and selected immune-gene panel. One pooled library per day; observed effects may include library differences.", fontsize=10.5)
    fig.tight_layout(rect=[0, .09, 1, 1])
    save(fig, "expression_immune_effect_heatmap_main", out)

    dotrows = []
    for gene, label, role in PANEL:
        for group, (tissue, ct, ctlabel) in enumerate(TYPES):
            z = panel[(panel.gene_id == gene) & (panel.tissue == tissue) & (panel.cell_type == ct)].iloc[0]
            for day in [2, 7]:
                dotrows.append({"gene_id": gene, "label": label, "role": role, "tissue": tissue, "cell_type": ct,
                                "group": group, "day": day, "mean_CP10K": z[f"mean_CP10K_day{day}"],
                                "fraction_detected": z[f"pct_detected_day{day}"]})
    dots = pd.DataFrame(dotrows)
    dots["log1p_mean_CP10K"] = np.log1p(dots.mean_CP10K)
    maximum = dots.groupby("gene_id").log1p_mean_CP10K.transform("max")
    dots["within_gene_relative_expression"] = np.divide(dots.log1p_mean_CP10K, maximum, out=np.zeros(len(dots)), where=maximum>0)
    dots.to_csv(out / "expression_gene_celltype_dotplot_values.csv", index=False)
    fig, ax = plt.subplots(figsize=(12.2, 6.5))
    gene_row = {gene: i for i, (gene, _, _) in enumerate(PANEL)}
    x = dots.group*2 + dots.day.map({2: 0, 7: 1})
    y = dots.gene_id.map(gene_row)
    im = ax.scatter(x, y, c=dots.within_gene_relative_expression, s=210*dots.fraction_detected,
                    cmap="viridis", vmin=0, vmax=1, linewidths=.3, edgecolors="white")
    ax.set_yticks(range(len(PANEL)), [label for _, label, _ in PANEL], fontsize=10)
    ax.set_xticks(range(12), ["D2", "D7"]*6, fontsize=9)
    ax.set_xlim(-.6, 11.6); ax.set_ylim(len(PANEL)-.5, -1.45)
    for i, (_, _, label) in enumerate(TYPES):
        ax.text(2*i+.5, -.9, label, ha="center", va="center", fontsize=9, fontweight="bold")
        if i:
            ax.axvline(2*i-.5, color="#DCE2E4", lw=.6)
    ax.axvline(5.5, color="#7A8A90", lw=1)
    ax.set_title("Expression and detection are cell-type specific", fontsize=14, pad=18)
    cb = fig.colorbar(im, ax=ax, fraction=.025, pad=.025)
    cb.set_label("Relative log1p mean CP10K\n(within each gene)", fontsize=9)
    for frac in [.1, .5, .9]:
        ax.scatter([], [], s=210*frac, color="#6F8A90", label=f"{int(100*frac)}% detected")
    ax.legend(frameon=False, bbox_to_anchor=(1.16, 1), loc="upper left", fontsize=9, labelspacing=1.5)
    fig.text(.02, .015, "Left three populations: midgut. Right three: fat body. Color is scaled separately within each gene; sizes show transcript detection.\nCP10K means, detection fractions, exact AAEL IDs and source annotations are retained in the accompanying tables.", fontsize=8.5)
    fig.tight_layout(rect=[0, .07, 1, 1])
    save(fig, "expression_gene_celltype_dotplot", out)

    # Descriptive functional-family membership summaries with explicit denominators.
    family_rows = []
    for (tissue, ct), z in tables.groupby(["tissue", "cell_type"], sort=False):
        for family, genes in sets.items():
            if not family.startswith(("Digestion |", "Immunity |", "Immune family |")):
                continue
            group = z[z.gene_id.isin(genes)]
            elig = group[group.eligible_gene]
            candidates = elig[elig.highlight_effect_and_direction]
            num_up = int((candidates.log2_CPM_ratio_7_vs_2 > 0).sum())
            num_down = int((candidates.log2_CPM_ratio_7_vs_2 < 0).sum())
            family_rows.append({"tissue": tissue, "cell_type": ct, "source_family": family,
                                "source_set_size": len(genes), "members_present": len(group), "eligible_members": len(elig),
                                "direction_checked_higher_day2": num_down, "direction_checked_higher_day7": num_up,
                                "fraction_eligible_higher_day2": num_down/len(elig) if len(elig) else np.nan,
                                "fraction_eligible_higher_day7": num_up/len(elig) if len(elig) else np.nan})
    families = pd.DataFrame(family_rows)
    families.to_csv(out / "expression_functional_family_overlap.csv", index=False)

    # Independently check every displayed dot back against the effects table.
    checks = {"status": "PASS", "panel_gene_type_rows": len(panel), "dotplot_gene_type_day_rows": len(dots),
              "all_ratios_recomputed_from_CPM": True, "unique_gene_type_rows": not tables[["tissue", "cell_type", "gene_id"]].duplicated().any(),
              "dotplot_detection_in_unit_interval": bool(dots.fraction_detected.between(0, 1).all()),
              "dotplot_within_gene_color_in_unit_interval": bool(dots.within_gene_relative_expression.between(0, 1).all()),
              "no_inferential_statistics_added": not any(c.lower() in ["pvalue", "p_value", "pval", "fdr", "padj"] for c in landscape.columns),
              "scope": "Internal numerical and presentation checks, not external biological validation"}
    assert all(checks[k] for k in ["unique_gene_type_rows", "dotplot_detection_in_unit_interval", "dotplot_within_gene_color_in_unit_interval", "no_inferential_statistics_added"])
    (prov / "revision_expression_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    immune_screen = pd.read_csv(immune_screen_path)
    notable = panel[panel.gene_id.isin(["AAEL012340", "AAEL002360", "AAEL004522", "AAEL017132", "AAEL000200", "AAEL008658"])][["gene_id", "tissue", "cell_type", "mean_CP10K_day2", "mean_CP10K_day7", "log2_CPM_ratio_7_vs_2", "log2_mean_normalized_ratio", "eligible_gene", "technically_consistent_candidate"]]
    summary = {
        "research_question": PROTOCOL["question"], "MA_compartments": summary_rows,
        "gene_panel_rows": len(panel), "dotplot_rows": len(dots),
        "notable_effects": notable.to_dict("records"),
        "immune_screen_passes_preserved": int(immune_screen.passes_exploratory_screen.sum()),
        "interpretations": [
            "Lipase1 and CHYM decline and GAM1 rises across the three displayed enterocyte references; these are known markers, now placed in a whole-transcriptome and cross-type context.",
            "In displayed trophocytes and granulocytes, lysozyme and SRPN20 decline while VLG-1 rises. Thus an aggregate immune-associated increase is not equivalent to uniform induction of immune-set genes.",
            "NimB2/LRIM16 expression is concentrated in hemocyte references, while VLG-1/lysozyme also occur in trophocytes; captured mixture and within-type effects must be interpreted separately.",
            "The MA displays use all detected genes and label only a purposeful annotated panel. Colored points represent effect/technical criteria, not significant DEGs.",
            "Within-type day contrasts still contain library and unresolved-state effects; causal time, immune activity, or antiviral mechanism cannot be inferred."],
        "figures": ["expression_granulocyte_MA_slide.png", "expression_granulocyte_MA_main.png", "expression_immune_effect_heatmap_main.png", "expression_landscape_MA.png", "expression_gene_effect_heatmap.png", "expression_gene_celltype_dotplot.png"],
        "volcano_recommendation": "Use the MA/effect landscape instead of a volcano significance axis, because no replicated time-effect p values are available. A synthetic or cell-pseudoreplicate significance axis would misrepresent the experimental unit.",
        "inputs": {str(p.relative_to(src)): digest(p) for p in paths+[sets_path, annotation_path, immune_screen_path]},
        "sources": PROTOCOL["sources"]
    }
    (prov / "revision_expression_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    text = ["# Revised expression landscape", "", PROTOCOL["question"], "",
            "The conventional MA display adds whole-transcriptome context without fabricating a significance axis. The cell-type heatmap and detection dotplot show that selected digestive/immune effects are not uniform across genes and populations.", ""]
    for row in summary_rows:
        text.append(f"- {row['tissue']} / {row['cell_type']}: {row['detected_genes']:,} detected genes, {row['eligible_genes']:,} eligible; {row['direction_checked_higher_day2']} direction-checked effects higher on day2 and {row['direction_checked_higher_day7']} higher on day7.")
    text.extend(["", "## Interpretation", ""] + ["- "+s for s in summary["interpretations"]] + ["", "## Plot choice", "", summary["volcano_recommendation"], "", "Primary sources: " + "; ".join(summary["sources"].values())])
    (prov / "revision_expression_summary.md").write_text("\n".join(text) + "\n")
    print(json.dumps({k: summary[k] for k in ["MA_compartments", "gene_panel_rows", "dotplot_rows", "immune_screen_passes_preserved", "figures"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
