#!/usr/bin/env python3
"""Post-midterm, effect-based immune candidate prioritization.

Uses observed pooled libraries only. No inferential p values, causal attribution,
biological confidence intervals, or validated-DEG labels are produced.
Default paths are relative to the self-contained final_project directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import textwrap
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
SEEDS = [17, 29, 43, 71, 101]
TARGETS = [500, 1000]
GRANULOCYTE = "Hemocyte_Granulocyte"
PANEL = ["AAEL017132", "AAEL000200", "AAEL008658"]
LABELS = {"AAEL017132": "C-type lysozyme\nAAEL017132",
          "AAEL000200": "VLG-1\nAAEL000200",
          "AAEL008658": "LRIM16\nAAEL008658"}
PROTOCOL = {
    "version": 1,
    "scope": "Post-midterm exploratory prioritization in the existing common fat-body compartment",
    "timing": "Rules written after inspection of existing decomposition outputs; not preregistered or independently validated",
    "immune_membership": "Union of source gene_sets.json keys beginning 'Immunity |' or 'Immune family |'; source membership alone does not establish immune function",
    "annotation": "At least one informative source symbol, abbreviation, or product description, excluding generic hypothetical/uncharacterized descriptions",
    "original_eligibility": "Existing mean CP10K >=0.5 and >=10% detection at either endpoint in eleven common fat-body reference types",
    "effect_gate": "max(abs(observed log2 ratio),abs(fixed-composition log2 ratio)) >=0.5; both ratios use +1 pseudocount",
    "depth_gate": "At BOTH 500 and 1000 UMIs: >=4/5 existing exact-depth draws eligible, and >=4/5 preserve original observed AND fixed-composition directions",
    "ranking": "Passing candidates first; decreasing max absolute original observed/fixed log2 ratio; gene ID breaks ties. No learned score, significance, or validation is implied",
    "all_failures": "All source immune members present in the count matrix retained in table, with every failed gate explicit",
    "granulocyte_panel": PANEL,
    "panel_selection": "Top two passing annotated candidates by the stated ranking, plus previous LRIM16 illustration retained regardless of failed gate",
    "granulocyte_checks": "CP10K means and detection among author-labelled granulocytes; all original cells, target-qualified cells before matching, and exact molecular matching",
    "molecular_matching": "Joint multivariate-hypergeometric draw of the three selected counts plus all other host counts aggregated into one category; preserves the exact joint marginal for the selected genes",
    "depth_targets": TARGETS,
    "seeds": SEEDS,
    "new_draws": "These panel-specific exact draws are newly computed and are not claimed to reproduce the bitstream of the prior full-matrix draws",
    "replication": "One independent pooled library per tissue and day; cells and molecule draws are not biological replicates",
    "specificity": "All reference-type expression/detection summaries are provided to check whether candidates are granulocyte-specific. They do not independently diagnose ambient RNA",
    "novelty": "Additional application and candidate interpretation, not a new statistical method or literature-first gene discovery",
    "pvalues": False,
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def savefig(fig, name: str, out: Path):
    fig.savefig(out / f"{name}.png", dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(out / f"{name}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def short_label(row) -> str:
    alias = next((row.get(field, "") for field in ["abbreviation", "symbol"]
                  if str(row.get(field, "")).strip() not in ["", "-"]), "")
    if alias:
        return f"{alias} ({row['gene_id']})"
    description = row.get("description", "")
    if description:
        description = description.replace(".", "").strip()
        return textwrap.shorten(description, width=31, placeholder="…") + f"\n{row['gene_id']}"
    return row["gene_id"]


def summary_rows(counts, total, obs, genes, condition, target=0, seed=0):
    rows = []
    for day in [2, 7]:
        sel = obs["day"].to_numpy() == day
        assert sel.sum() > 0
        means = (counts[sel] * (10000 / total[sel, None])).mean(axis=0)
        detection = (counts[sel] > 0).mean(axis=0)
        for j, gene in enumerate(genes):
            rows.append({"gene_id": gene, "condition": condition, "target": target,
                         "seed": seed, "day": day, "n_cells": int(sel.sum()),
                         "mean_CP10K": float(means[j]), "fraction_detected": float(detection[j]),
                         "median_original_host_UMIs": float(np.median(obs.loc[sel, "total_host_UMIs"]))})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-root", type=Path, default=ROOT)
    ap.add_argument("--output-root", type=Path, default=ROOT)
    args = ap.parse_args()
    src, final = args.input_root.resolve(), args.output_root.resolve()
    out = final / "results" / "immune_candidates"
    prov = final / "provenance"
    out.mkdir(parents=True, exist_ok=True)
    prov.mkdir(parents=True, exist_ok=True)
    protocol_file = prov / "immune_candidate_protocol.json"
    if protocol_file.exists():
        assert json.loads(protocol_file.read_text()) == PROTOCOL, "Version the protocol before changing its rules."
    else:
        protocol_file.write_text(json.dumps(PROTOCOL, indent=2) + "\n")

    sets_path = src / "data/gene_sets.json"
    ann_path = src / "data/gene_annotation.csv"
    count_path = src / "data/processed/fatbody_counts.h5ad"
    base_path = src / "results/tables/fatbody_composition_state_decomposition.csv.gz"
    draw_path = src / "results/tables/extension_exact_depth_draws.csv.gz"
    temporal_path = src / "results/tables/fatbody_all_temporal_effects.csv.gz"
    extension_summary_path = src / "results/tables/extension_summary.csv"
    sets = json.loads(sets_path.read_text())
    immune_sets = {k: v for k, v in sets.items() if k.startswith(("Immunity |", "Immune family |"))}
    immune_genes = sorted({gene for values in immune_sets.values() for gene in values})
    memberships = {gene: "; ".join(k for k, values in immune_sets.items() if gene in values) for gene in immune_genes}
    annotation = pd.read_csv(ann_path).fillna("").set_index("gene_id")
    b = pd.read_csv(base_path).fillna("")
    b = b[b.gene_id.isin(immune_genes)].copy()
    # Explicitly use the frozen source annotation rather than ad hoc symbol guessing.
    for col in ["symbol", "description", "abbreviation"]:
        b[col] = b.gene_id.map(annotation[col]).fillna("")
    b["immune_membership"] = b.gene_id.map(memberships)
    informative = b[["symbol", "abbreviation"]].apply(lambda x: ~x.str.strip().isin(["", "-"])).any(axis=1)
    informative |= (b.description.str.strip().ne("") & ~b.description.str.contains("hypothetical|uncharacterized|unknown", case=False, regex=True))
    b["informative_annotation"] = informative
    b["effect_strength"] = b[["observed_log2_ratio", "standardized_log2_ratio"]].abs().max(axis=1)
    b["effect_gate"] = b.effect_strength >= 0.5
    d = pd.read_csv(draw_path)
    d = d[(d.tissue == "fatbody") & d.gene_id.isin(b.gene_id)].copy()
    original = b.set_index("gene_id")
    d["observed_direction_preserved"] = np.sign(d.observed_log2_ratio.to_numpy()) == np.sign(d.gene_id.map(original.observed_log2_ratio).to_numpy())
    d["fixed_direction_preserved"] = np.sign(d.standardized_log2_ratio.to_numpy()) == np.sign(d.gene_id.map(original.standardized_log2_ratio).to_numpy())
    for target in TARGETS:
        dt = d[d.target == target].groupby("gene_id")
        for col, name in [("eligible_gene", "eligibility_fraction"), ("observed_direction_preserved", "observed_direction_agreement"),
                          ("fixed_direction_preserved", "fixed_direction_agreement")]:
            b[f"{name}_{target}"] = b.gene_id.map(dt[col].mean())
        b[f"depth_gate_{target}"] = (b[f"eligibility_fraction_{target}"] >= 0.8) & (b[f"observed_direction_agreement_{target}"] >= 0.8) & (b[f"fixed_direction_agreement_{target}"] >= 0.8)
        b[f"original_category_recurrence_{target}"] = b.gene_id.map(
            d[d.target == target].assign(same=lambda z: z.category == z.gene_id.map(original.category)).groupby("gene_id")["same"].mean())
    b["passes_exploratory_screen"] = b.informative_annotation & b.eligible_gene & b.effect_gate & b.depth_gate_500 & b.depth_gate_1000
    def failures(row):
        gates = [("informative_annotation", "no informative source product/symbol"), ("eligible_gene", "original expression/detection gate"),
                 ("effect_gate", "original effect <0.5"), ("depth_gate_500", "500-UMI eligibility/direction gate"),
                 ("depth_gate_1000", "1000-UMI eligibility/direction gate")]
        return "; ".join(label for field, label in gates if not row[field]) or "none"
    b["failed_gates"] = b.apply(failures, axis=1)
    b = b.sort_values(["passes_exploratory_screen", "effect_strength", "gene_id"], ascending=[False, False, True]).reset_index(drop=True)
    b["display_label"] = b.apply(short_label, axis=1)
    b["passing_rank"] = pd.Series(pd.NA, index=b.index, dtype="Int64")
    b.loc[b.passes_exploratory_screen, "passing_rank"] = np.arange(1, b.passes_exploratory_screen.sum() + 1)
    assert b.loc[b.gene_id == "AAEL008658", "eligibility_fraction_500"].iloc[0] < 0.8
    assert not b.loc[b.gene_id == "AAEL008658", "passes_exploratory_screen"].iloc[0]
    assert b[b.passes_exploratory_screen].gene_id.iloc[:2].tolist() == PANEL[:2], "Version panel selection if ranking changes."

    a = ad.read_h5ad(count_path)
    C = sparse.csr_matrix(a.X)
    assert np.all(C.data >= 0) and np.all(C.data == np.floor(C.data))
    total = np.asarray(C.sum(axis=1)).ravel()
    assert (total > 0).all()
    obs = a.obs.copy()
    obs["total_host_UMIs"] = total
    day = obs.day.to_numpy()
    types = obs.author_cell_type.astype(str).to_numpy()
    ntypes = pd.crosstab(obs.author_cell_type, obs.day)
    common = sorted(ntypes.index[(ntypes[2] >= 100) & (ntypes[7] >= 100)].astype(str))
    assert len(common) == 11
    keep = np.isin(types, common)
    gindices = a.var_names.get_indexer(b.gene_id)
    assert (gindices >= 0).all()
    for endpoint in [2, 7]:
        idx = keep & (day == endpoint)
        b[f"fraction_detected_day{endpoint}"] = np.asarray((C[idx][:, gindices] > 0).mean(axis=0)).ravel()
    b.to_csv(out / "immune_candidate_ranked.csv", index=False)
    b[b.passes_exploratory_screen].to_csv(out / "immune_candidates_passing.csv", index=False)
    b[b.eligible_gene & b.effect_gate].to_csv(out / "immune_candidates_effect_eligible.csv", index=False)

    # Preserve the existing within-type baseline technical checks as secondary context.
    temporal_cols = ["gene_id", "cell_type", "n_day2", "n_day7", "mean_CP10K_day2", "mean_CP10K_day7", "pct_detected_day2", "pct_detected_day7", "log2_CPM_ratio_7_vs_2", "log2_mean_normalized_ratio", "normalization_direction_agreement", "thinning_direction_agreement", "balanced_cell_sign_agreement", "technically_consistent_candidate"]
    temporal = pd.read_csv(temporal_path, usecols=temporal_cols)
    temporal[(temporal.cell_type == GRANULOCYTE) & temporal.gene_id.isin(b[b.eligible_gene & b.effect_gate].gene_id)].to_csv(out / "granulocyte_existing_temporal_checks.csv", index=False)

    passing = b[b.passes_exploratory_screen]
    specificity_genes = list(dict.fromkeys(passing.gene_id.tolist() + PANEL + ["AAEL019650"]))
    sp_idx = a.var_names.get_indexer(specificity_genes)
    specificity = []
    for ct in sorted(set(types)):
        for endpoint in [2, 7]:
            mask = (types == ct) & (day == endpoint)
            if not mask.any():
                continue
            matrix = C[mask][:, sp_idx]
            means = np.asarray(matrix.multiply((10000 / total[mask])[:, None]).mean(axis=0)).ravel()
            frac = np.asarray((matrix > 0).mean(axis=0)).ravel()
            for i, gene in enumerate(specificity_genes):
                specificity.append({"gene_id": gene, "cell_type": ct, "day": endpoint, "n_cells": int(mask.sum()),
                                    "mean_CP10K": float(means[i]), "fraction_detected": float(frac[i]),
                                    "common_compartment": ct in common})
    sp = pd.DataFrame(specificity)
    sp.to_csv(out / "candidate_reference_type_specificity.csv", index=False)

    # A small selected-gene exact marginal is mathematically equivalent to keeping
    # all gene categories for these outcomes; the rest are aggregated explicitly.
    gran = types == GRANULOCYTE
    panel_counts = C[gran][:, a.var_names.get_indexer(PANEL)].toarray().astype(np.int64)
    gran_obs = obs.loc[gran].copy().reset_index(drop=True)
    gran_total = total[gran].astype(np.int64)
    rows = summary_rows(panel_counts, gran_total, gran_obs, PANEL, "All retained cells")
    coverage = []
    for target in TARGETS:
        good = gran_total >= target
        x = panel_counts[good]
        t = gran_total[good]
        go = gran_obs.loc[good].reset_index(drop=True)
        for endpoint in [2, 7]:
            coverage.append({"target": target, "day": endpoint, "n_qualified": int((go.day == endpoint).sum()),
                             "n_all_granulocytes": int((gran_obs.day == endpoint).sum())})
        rows.extend(summary_rows(x, t, go, PANEL, f"Qualified >= {target}", target))
        categories = np.column_stack((x, t - x.sum(axis=1)))
        assert (categories >= 0).all() and np.array_equal(categories.sum(axis=1), t)
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            thin = np.vstack([rng.multivariate_hypergeometric(v, target) for v in categories])
            assert np.all(thin.sum(axis=1) == target)
            rows.extend(summary_rows(thin[:, :len(PANEL)], np.full(len(thin), target), go, PANEL,
                                     f"Exact {target}", target, seed))
    panel_results = pd.DataFrame(rows)
    panel_results.to_csv(out / "granulocyte_selected_gene_depth_draws.csv", index=False)
    med = panel_results.groupby(["gene_id", "condition", "target", "day"], as_index=False).agg(
        mean_CP10K=("mean_CP10K", "median"), fraction_detected=("fraction_detected", "median"),
        n_cells=("n_cells", "first"), n_technical_draws=("seed", "size"))
    med.to_csv(out / "granulocyte_selected_gene_summary.csv", index=False)
    pd.DataFrame(coverage).to_csv(out / "granulocyte_depth_coverage.csv", index=False)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "bold", "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.3), gridspec_kw={"width_ratios": [1, 1.15]})
    effect = b[b.eligible_gene & b.effect_gate]
    for passed, color, label in [(False, "#A8AFB4", "Fails annotation or depth gate"), (True, "#1C7882", "Passes exploratory screen")]:
        z = effect[effect.passes_exploratory_screen == passed]
        axes[0].scatter(z.observed_log2_ratio, z.standardized_log2_ratio, s=45, color=color, label=f"{label} ({len(z)})", edgecolors="white", linewidths=.5)
    for gene, offset in {"AAEL017132": (7, -17), "AAEL000200": (7, 9), "AAEL008658": (7, -13), "AAEL019650": (-87, 11)}.items():
        z = b[b.gene_id == gene].iloc[0]
        alias = z.abbreviation or ("Lysozyme" if gene == "AAEL017132" else gene)
        axes[0].annotate(alias, (z.observed_log2_ratio, z.standardized_log2_ratio), xytext=offset, textcoords="offset points", fontsize=9)
    axes[0].plot([-1.5, 1.5], [-1.5, 1.5], color="#B7BFC2", ls="--", lw=.8)
    axes[0].axhline(0, color="#CBD0D2", lw=.7)
    axes[0].axvline(0, color="#CBD0D2", lw=.7)
    axes[0].set(xlabel="Observed log₂ ratio", ylabel="Fixed-composition log₂ ratio", title="A  Source immune-set candidates", xlim=(-1.55, 1.55), ylim=(-1.55, 1.55))
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    show = pd.concat([passing.head(7), b[b.gene_id == "AAEL008658"]]).drop_duplicates("gene_id")
    heatcols = ["observed_log2_ratio", "standardized_log2_ratio", "median_standardized_log2_ratio_at_500", "median_standardized_log2_ratio_at_1000"]
    values = show[heatcols].to_numpy(float)
    lim = max(1.4, np.abs(values).max())
    im = axes[1].imshow(values, cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), aspect="auto")
    axes[1].set_yticks(np.arange(len(show)), [short_label(z) for _, z in show.iterrows()], fontsize=8.5)
    axes[1].set_xticks(np.arange(4), ["Observed", "Fixed\noriginal", "Fixed\n500 UMI", "Fixed\n1,000 UMI"], fontsize=9)
    for row in range(len(show)):
        for col in range(4):
            axes[1].text(col, row, f"{values[row,col]:.2f}", ha="center", va="center", fontsize=8,
                         color="white" if abs(values[row,col]) > 0.8*lim else "#20252B")
    axes[1].set_title("B  Ranked contrasts and depth checks")
    cbar = fig.colorbar(im, ax=axes[1], fraction=.034, pad=.035)
    cbar.set_label("log₂[(day 7 mean + 1)/(day 2 mean + 1)]", fontsize=8)
    fig.suptitle("Fat-body immune candidates differ after holding cell composition fixed", fontsize=13, y=1.035)
    fig.text(.01, -.01, "500/1,000-UMI columns: median of five exact-depth draws. LRIM16 is retained as a comparison; it fails the 500-UMI detection gate.", fontsize=9)
    fig.tight_layout(w_pad=2.3)
    savefig(fig, "immune_candidate_composition_and_depth", out)

    assert all(z["n_qualified"] == z["n_all_granulocytes"] for z in coverage), "Revisit the matched-subset figure if granulocyte qualification changes."
    conditions = ["All retained cells", "Exact 500", "Exact 1000"]
    xticklabels = ["Original", "500 UMI\nmatched", "1,000 UMI\nmatched"]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), sharex=True)
    for col, gene in enumerate(PANEL):
        for endpoint, color in [(2, "#D17A33"), (7, "#1C7882")]:
            z = med[(med.gene_id == gene) & (med.day == endpoint)].set_index("condition").loc[conditions]
            axes[0, col].plot(np.arange(3), z.mean_CP10K, "o-", color=color, lw=1.5, ms=5, label=f"Day {endpoint}")
            axes[1, col].plot(np.arange(3), 100*z.fraction_detected, "o-", color=color, lw=1.5, ms=5)
            for idx, condition in [(1, "Exact 500"), (2, "Exact 1000")]:
                draws = panel_results[(panel_results.gene_id == gene) & (panel_results.day == endpoint) & (panel_results.condition == condition)]
                axes[0, col].scatter(np.full(len(draws), idx), draws.mean_CP10K, color=color, s=12, alpha=.35)
                axes[1, col].scatter(np.full(len(draws), idx), 100*draws.fraction_detected, color=color, s=12, alpha=.35)
        axes[0, col].set_title(LABELS[gene], fontsize=11)
        axes[0, col].set_ylim(bottom=0)
        axes[1, col].set_ylim(0, 100)
        axes[1, col].set_xticks(np.arange(3), xticklabels, fontsize=8.5)
        for ax in axes[:, col]:
            ax.grid(axis="y", color="#E3E7E8", lw=.6)
            ax.set_axisbelow(True)
    axes[0, 0].set_ylabel("Mean per-cell CP10K")
    axes[1, 0].set_ylabel("Cells with detected transcript (%)")
    axes[0, 2].legend(frameon=False, fontsize=9)
    fig.suptitle("Within captured granulocytes, immune candidates change in different directions", fontsize=13, y=1.02)
    fig.text(.01, .01, "Author-labelled granulocytes: day 2 n=1,129; day 7 n=2,554. All cells qualify at both target depths.\nMatched estimates are medians of five technical draws, with individual draws shown faintly. These are not biological replicates.", fontsize=9)
    fig.tight_layout(h_pad=1.4, w_pad=1.8, rect=[0, .105, 1, .98])
    savefig(fig, "granulocyte_expression_and_detection", out)

    # A compact main-presentation version; the full technical check stays separate.
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.9))
    for ax, gene in zip(axes, PANEL):
        z = med[(med.gene_id == gene) & (med.condition == "All retained cells")].set_index("day").loc[[2, 7]]
        values = z.mean_CP10K.to_numpy()
        ax.plot([0, 1], values, color="#AAB3B5", lw=1.3, zorder=1)
        ax.scatter([0, 1], values, c=["#D17A33", "#1C7882"], s=80, zorder=2)
        for x, value in enumerate(values):
            ax.annotate(f"{value:.2f}", (x, value), xytext=(0, 10), textcoords="offset points", ha="center", fontsize=12)
        ax.set_title(LABELS[gene], fontsize=12)
        ax.set_xticks([0, 1], ["Day 2", "Day 7"], fontsize=11)
        ax.set_xlim(-.3, 1.3)
        ax.set_ylim(0, max(values)*1.28)
        ax.grid(axis="y", color="#E3E7E8", lw=.6)
        ax.set_axisbelow(True)
        ax.text(.5, -.21, f"Detected: {100*z.loc[2,'fraction_detected']:.1f}% to {100*z.loc[7,'fraction_detected']:.1f}%", transform=ax.transAxes, ha="center", fontsize=10)
    axes[0].set_ylabel("Mean per-cell CP10K", fontsize=11)
    fig.suptitle("Immune genes show mixed directions within captured granulocytes", fontsize=14, y=1.045)
    fig.text(.01, .005, "Day 2: 1,129 cells; day 7: 2,554 cells. One pooled library per timepoint. Panels use separate vertical scales.", fontsize=9)
    fig.tight_layout(w_pad=2.2, rect=[0, .05, 1, 1])
    savefig(fig, "granulocyte_selected_genes_presentation", out)

    # Cross-type specificity is essential context for a within-granulocyte story.
    specificity_types = ["Hemocyte_Granulocyte", "Hemocyte_Oenocytoid", "Trophocyte_1", "Trophocyte_2", "Trophocyte_3", "Epidermal_cell"]
    panelsp = sp[sp.gene_id.isin(PANEL + ["AAEL019650"]) & sp.cell_type.isin(specificity_types)]
    fig, ax = plt.subplots(figsize=(10.3, 4.8))
    plotgenes = PANEL + ["AAEL019650"]
    xs, ys, colors, sizes = [], [], [], []
    for i, ct in enumerate(specificity_types):
        for endpoint, delta in [(2, -.16), (7, .16)]:
            for j, gene in enumerate(plotgenes):
                z = panelsp[(panelsp.cell_type == ct) & (panelsp.day == endpoint) & (panelsp.gene_id == gene)].iloc[0]
                xs.append(j+delta);ys.append(i);colors.append(np.log1p(z.mean_CP10K));sizes.append(8+230*z.fraction_detected)
    im = ax.scatter(xs, ys, c=colors, s=sizes, cmap="viridis", vmin=0, edgecolors="white", linewidths=.3)
    ax.set_xticks(range(4), ["Lysozyme\nAAEL017132", "VLG-1\nAAEL000200", "LRIM16\nAAEL008658", "NimB2\nAAEL019650"])
    ax.set_yticks(range(len(specificity_types)), [ct.replace("_", " ") for ct in specificity_types])
    ax.invert_yaxis()
    ax.set_title("Candidate expression is not confined to granulocytes", pad=18)
    ax.set_xlim(-.55, 3.55)
    ax.text(.01, 1.015, "Within each gene: left dot = day 2; right dot = day 7", transform=ax.transAxes, fontsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=.034, pad=.03)
    cb.set_label("log1p(mean CP10K)")
    for frac in [.1, .5, .9]:
        ax.scatter([], [], s=8+230*frac, color="#6A858A", label=f"{int(100*frac)}% detected")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.10, 1.0), fontsize=9, labelspacing=1.5)
    fig.text(.02, -.015, "Selected reference types shown. NimB2 is a published hemocyte marker. Cross-type expression alone cannot diagnose ambient RNA.", fontsize=9)
    fig.tight_layout()
    savefig(fig, "immune_candidate_reference_type_specificity", out)

    all_ext = pd.read_csv(extension_summary_path)
    assert int(all_ext.robust_reversals.sum()) == 0
    basepanel = med[med.condition == "All retained cells"]
    baseline_gran = temporal[(temporal.cell_type == GRANULOCYTE) & temporal.gene_id.isin(PANEL)].set_index("gene_id")
    mean_errors, detection_errors = [], []
    for endpoint in [2, 7]:
        new = basepanel[basepanel.day == endpoint].set_index("gene_id").loc[PANEL]
        mean_errors.extend(abs(new.mean_CP10K.to_numpy() - baseline_gran.loc[PANEL, f"mean_CP10K_day{endpoint}"].to_numpy()))
        detection_errors.extend(abs(new.fraction_detected.to_numpy() - baseline_gran.loc[PANEL, f"pct_detected_day{endpoint}"].to_numpy()))
    assert max(mean_errors) < 3e-5, "New means disagree with the independent baseline summary."
    assert max(detection_errors) < 1e-12
    identity_error = float(np.max(abs(b.composition_component + b.within_type_component - b.observed_delta)))
    assert identity_error < 1e-7
    checks = {
        "status": "PASS", "source_gene_ids_unique": bool(b.gene_id.is_unique),
        "all_source_immune_members_present": len(b) == len(immune_genes),
        "decomposition_identity_max_error": identity_error,
        "independent_baseline_granulocyte_mean_max_error": float(max(mean_errors)),
        "independent_baseline_detection_max_error": float(max(detection_errors)),
        "LRIM16_detection_failure_preserved": not bool(b.loc[b.gene_id == "AAEL008658", "passes_exploratory_screen"].iloc[0]),
        "zero_robust_reversals_preserved": int(all_ext.robust_reversals.sum()) == 0,
        "granulocyte_target_qualification_does_not_change_cells": all(z["n_qualified"] == z["n_all_granulocytes"] for z in coverage),
        "no_pvalue_or_FDR_columns_added": not any(col.lower() in ["pvalue", "p_value", "pval", "fdr", "padj"] for col in b.columns),
        "scope": "Internal identity/source/arithmetic checks; not external biological validation"
    }
    assert all(checks[key] for key in ["source_gene_ids_unique", "all_source_immune_members_present", "LRIM16_detection_failure_preserved", "zero_robust_reversals_preserved", "granulocyte_target_qualification_does_not_change_cells", "no_pvalue_or_FDR_columns_added"])
    (prov / "immune_candidate_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    panel_summary = {}
    for gene in PANEL:
        z = basepanel[basepanel.gene_id == gene].set_index("day")
        panel_summary[gene] = {"mean_CP10K_day2": float(z.loc[2, "mean_CP10K"]),
                              "mean_CP10K_day7": float(z.loc[7, "mean_CP10K"]),
                              "detected_fraction_day2": float(z.loc[2, "fraction_detected"]),
                              "detected_fraction_day7": float(z.loc[7, "fraction_detected"])}
    summary = {
        "source_immune_members": len(immune_genes), "members_in_count_matrix": len(b),
        "original_expression_detection_eligible": int(b.eligible_gene.sum()),
        "original_eligible_and_effect_gate": int((b.eligible_gene & b.effect_gate).sum()),
        "original_effect_eligible_with_informative_annotation": int((b.eligible_gene & b.effect_gate & b.informative_annotation).sum()),
        "passes_exploratory_screen": int(b.passes_exploratory_screen.sum()),
        "passing_genes": passing.gene_id.tolist(),
        "all_gene_robust_reversals_retained": int(all_ext.robust_reversals.sum()),
        "LRIM16_passes_screen": False,
        "LRIM16_eligible_draw_fraction_500": float(b.loc[b.gene_id == "AAEL008658", "eligibility_fraction_500"].iloc[0]),
        "LRIM16_eligible_draw_fraction_1000": float(b.loc[b.gene_id == "AAEL008658", "eligibility_fraction_1000"].iloc[0]),
        "granulocyte_all_cell_summary": panel_summary,
        "granulocyte_depth_coverage": coverage,
        "granulocyte_matched_subset_unchanged": True,
        "interpretation": [
            "Source immune-set genes do not show a uniform direction of expression change.",
            "C-type lysozyme decreases and VLG-1 increases within the captured granulocyte reference type; the same marker panel is not granulocyte-specific.",
            "LRIM16 has a stronger aggregate than fixed-mixture increase, but fails the prespecified inherited 500-UMI eligibility rule.",
            "Passing these heuristic gates supports candidate prioritization under measured technical choices, not biological validation or FDR control.",
            "Within-type changes may reflect cell states, capture, library effects, or endogenous-virus differences; no new granulocyte states or ambient-RNA correction are inferred."],
        "figures": ["immune_candidate_composition_and_depth.png", "granulocyte_expression_and_detection.png", "granulocyte_selected_genes_presentation.png", "immune_candidate_reference_type_specificity.png"],
        "inputs": {str(path.relative_to(src)): sha256(path) for path in [sets_path, ann_path, count_path, base_path, draw_path, temporal_path, extension_summary_path]},
        "reproduction": "python scripts/20_immune_candidates.py (from the self-contained final_project root)"
    }
    (prov / "immune_candidate_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    md = ["# Additional immune-candidate exploration", "",
          f"Among {len(b)} source immune-set genes present in the matrix, {int((b.eligible_gene & b.effect_gate).sum())} passed the original expression/detection and effect-size gates. {len(passing)} additionally had informative source annotations and passed both exact-depth eligibility/direction gates. This is a post-midterm prioritization screen, not a list of validated DEGs.", "",
          "Passing candidates in descending descriptive effect strength: " + ", ".join(passing.gene_id) + ".", "",
          "## Within captured granulocytes", ""]
    for gene in PANEL:
        z = panel_summary[gene]
        md.append(f"- {gene}: mean CP10K {z['mean_CP10K_day2']:.3f} → {z['mean_CP10K_day7']:.3f}; detection {100*z['detected_fraction_day2']:.1f}% → {100*z['detected_fraction_day7']:.1f}% (day 2 → day 7).")
    md.extend(["", "These directions are not uniform across immune genes. Candidate expression also occurs in trophocytes and other captured reference types. This check does not diagnose or correct ambient RNA and does not establish new cell states.", "",
               "LRIM16/AAEL008658 remains a mixture-associated illustration. It fails 500-UMI detection eligibility and must not be described as passing all gates. Zero robust direction reversals from the prior extension are preserved.", "",
               "The sample unit remains one pooled library per timepoint. Exact molecular draws quantify sensitivity within these observations, not biological replication."])
    (prov / "immune_candidate_summary.md").write_text("\n".join(md) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k not in ["inputs", "interpretation", "granulocyte_depth_coverage"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
