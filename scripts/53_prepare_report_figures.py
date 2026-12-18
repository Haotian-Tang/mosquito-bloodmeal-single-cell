"""Create five print-sized report figures from frozen project results.

No clustering, gene selection, significance testing or count normalization is
performed here. Run with the project's scientific Python environment. Inputs
and outputs are relative to --root; Matplotlib, NumPy and Pillow are required.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "mosquito-report-v9-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.text import Text
import numpy as np
from PIL import Image


WIDTH = 6.7
DAY2 = "#8C9CA9"
DAY7 = "#164678"
MIX = "#DC813A"
WITHIN = "#187F89"
INK = "#202B35"
GRID = "#E3E7EA"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.5,
    "axes.titlesize": 12, "axes.labelsize": 10.5,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "legend.fontsize": 10.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": "#6C747B",
    "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK,
    "svg.fonttype": "none", "pdf.fonttype": 42,
    "figure.facecolor": "white", "axes.facecolor": "white",
})


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def tidy(ax, axis="y"):
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color=GRID, linewidth=.7)
    ax.tick_params(length=3, width=.6)
    for spine in ax.spines.values():
        spine.set_linewidth(.6)


def text(ax, x, y, value, **kwargs):
    return ax.text(x, y, value, transform=ax.transAxes,
                   fontsize=kwargs.pop("fontsize", 10.5), **kwargs)


def arrow(ax, a, b, color="#738594"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=10,
                                 linewidth=1, color=color, transform=ax.transAxes))


def tube(ax, x, y, color):
    ax.add_patch(FancyBboxPatch((x-.025, y-.055), .05, .11,
        boxstyle="round,pad=.002,rounding_size=.008", facecolor="#FAFCFD",
        edgecolor=DAY7, linewidth=.9, transform=ax.transAxes))
    ax.add_patch(FancyBboxPatch((x-.020, y-.050), .04, .052,
        boxstyle="round,pad=.001,rounding_size=.006", facecolor=color,
        edgecolor="none", transform=ax.transAxes))
    ax.add_patch(Rectangle((x-.030, y+.048), .06, .018,
        facecolor=DAY7, edgecolor="none", transform=ax.transAxes))


def add_image(fig, source, rect):
    ax = fig.add_axes(rect)
    with Image.open(source) as image:
        ax.imshow(np.asarray(image))
    ax.set_axis_off()
    return ax


def figure1(root):
    fig = plt.figure(figsize=(WIDTH, 3.65))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    text(ax, .03, .95, "Bloodmeal and pooled single-cell sampling", fontsize=12, weight="bold")
    add_image(fig, root/"assets/feedback_v7/large_cup_three_feeding.png", [.015, .38, .23, .35])
    text(ax, .13, .33, "Rabbit red-cell meal\nMembrane feeding", ha="center", va="top")
    for day, y, color in [(2, .70, DAY2), (7, .37, DAY7)]:
        add_image(fig, root/"assets/feedback_v7/pool_7_females.png", [.285, y-.067, .24, .16])
        text(ax, .405, y+.125, f"Day {day}", ha="center", weight="bold", color=color)
        text(ax, .405, y-.105, "7 females", ha="center", va="top")
        arrow(ax, (.245, .55), (.282, y))
        arrow(ax, (.530, y+.01), (.590, y+.01))
        tube(ax, .680, y, MIX)
        tube(ax, .875, y, WITHIN)
        gut = 7512 if day == 2 else 6935
        fat = 13400 if day == 2 else 14326
        text(ax, .680, y-.095, f"{gut:,} cells", ha="center", va="top")
        text(ax, .875, y-.095, f"{fat:,} cells", ha="center", va="top")
    text(ax, .680, .88, "Midgut", ha="center", weight="bold", color=MIX)
    text(ax, .875, .88, "Fat body", ha="center", weight="bold", color=WITHIN)
    text(ax, .780, .79, "Paired tissues; separate pools", ha="center", fontsize=10.0)
    ax.plot([.03, .97], [.18, .18], transform=ax.transAxes, color=GRID, linewidth=1)
    text(ax, .5, .13, "Each pool processed separately by 10x scRNA-seq", ha="center")
    text(ax, .5, .065, "4 libraries  ·  1 pool per tissue and day  ·  42,173 retained cells", ha="center")
    return fig


def figure2(root, atlas, audit, story):
    points = read_csv(root/"results/evidence_v7/fatbody_all_cells_umap.csv.gz")
    assert len(points) == len({p["cell_barcode"] for p in points}) == 27726
    xy = np.array([[float(p["UMAP1"]), float(p["UMAP2"])] for p in points])
    colors = [p["display_color"] for p in points]
    fig = plt.figure(figsize=(WIDTH, 4.60))
    ax = fig.add_axes([.065, .49, .915, .435])
    order = np.random.default_rng(47).permutation(len(points))
    collection = ax.scatter(xy[order, 0], xy[order, 1], c=np.array(colors)[order],
                            s=.75, linewidths=0, alpha=.80, rasterized=True)
    assert len(collection.get_offsets()) == 27726
    assert len({p["author_cell_type"] for p in points}) == 16
    assert len({p["display_group"] for p in points}) == 9
    assert Counter(int(p["day"]) for p in points) == Counter({2: 13400, 7: 14326})
    cut = audit["region_orientation"]["cut_UMAP1"]
    assert Counter(("left" if float(p["UMAP1"]) < cut else "right", int(p["day"])) for p in points) == Counter({("left", 7): 14326, ("left", 2): 1, ("right", 2): 13399})
    ax.set(xlim=(-8.4, 19), ylim=(-4.1, 25.3), xticks=[], yticks=[])
    ax.text(.975, .025, "UMAP 1", transform=ax.transAxes, ha="right", va="bottom", fontsize=10.5)
    ax.set_ylabel("UMAP 2", labelpad=1)
    ax.set_title("A  Full fat-body atlas: 27,726 cells", loc="left", weight="bold", pad=8)
    for h in audit["granulocyte_highlights"]:
        ax.add_patch(Ellipse(h["center"], h["width"], h["height"],
                            facecolor="none", edgecolor=MIX, linewidth=1.2))
    for day, label_pos in [(7, (-6.7, 20.5)), (2, (7.8, 18.5))]:
        t = next(t for t in audit["label_targets"] if t["day"] == day and t["display_group"] == "Granulocytes")
        ax.annotate("Granulocytes", xy=(t["target_x"], t["target_y"]), xytext=label_pos,
                    fontsize=10.5, color="#A55119", weight="bold",
                    arrowprops={"arrowstyle": "-", "lw": .8, "color": MIX})
    for x, value in [(-1.9, "Predominantly day 7"), (11.7, "Predominantly day 2")]:
        ax.text(x, 24.2, value, ha="center", va="center", fontsize=10.5, color=DAY7, weight="bold")
    handles = [Line2D([], [], linestyle="none", marker="o", markersize=4,
                      color=g["display_color"], label=g["display_group"]) for g in atlas["groups"]]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.535, .412),
               ncol=3, frameon=False, handletextpad=.35, columnspacing=1.2,
               labelspacing=.42, fontsize=10.0)
    bar = fig.add_axes([.22, .105, .61, .17])
    fractions = [story[f"day{d}"]["granulocyte_percent"] for d in (2, 7)]
    rects = bar.bar([0, 1], fractions, width=.48, color=MIX)
    bar.set(ylim=(0, 25), yticks=[0, 10, 20], xlim=(-.8, 1.8))
    bar.set_ylabel("Captured (%)", labelpad=6)
    bar.set_xticks([0, 1], ["Day 2\n1,129 / 13,233", "Day 7\n2,554 / 13,915"])
    for b, value in zip(rects, fractions):
        bar.text(b.get_x()+b.get_width()/2, value+.7, f"{value:.1f}%", ha="center", fontsize=10.5, weight="bold")
    tidy(bar)
    fig.text(.065, .315, "B  Granulocyte fraction within 11 shared types", fontsize=12, weight="bold")
    return fig


def profile_bars(ax, profiles, xlabel=True, annotate_day7=True):
    y = np.arange(len(profiles))
    a = np.array([p["mean_day2"] for p in profiles])
    b = np.array([p["mean_day7"] for p in profiles])
    ax.barh(y-.17, a, height=.30, color=DAY2, label="Day 2")
    ax.barh(y+.17, b, height=.30, color=DAY7, label="Day 7")
    xmax = max(a.max(), b.max())*1.19
    ax.set_xlim(0, xmax); ax.set_ylim(len(y)-.50, -.65)
    for j, (v2, v7) in enumerate(zip(a, b)):
        ax.text(v2+xmax*.018, j-.17, f"{v2:.2f}", va="center", fontsize=10.5)
        if annotate_day7:
            label = f"{v7:.3f}" if 0 < v7 < .1 else f"{v7:.2f}"
            ax.text(v7+xmax*.018, j+.17, label, va="center", fontsize=10.5, color=DAY7)
    if xlabel:
        ax.set_xlabel("Mean per-cell CP10K")
    tidy(ax, "x")


def figure3(evidence):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.35), sharey=True)
    fig.subplots_adjust(left=.205, right=.975, top=.86, bottom=.23, wspace=.32)
    for ax, g, panel in zip(axes, evidence["genes"], "AB"):
        profile_bars(ax, g["profiles"])
        ax.set_title(f"{panel}  {g['label']}", loc="left", weight="bold", pad=9)
    axes[0].set_yticks(range(3), [p["label"] for p in evidence["genes"][0]["profiles"]])
    axes[0].set_xticks([0, 20, 40]); axes[1].set_xticks([0, 5, 10])
    axes[1].set_xlim(0, 16)
    axes[1].tick_params(labelleft=False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.55, .015))
    return fig


def grouped_means(ax, data, near_zero=False):
    x = np.array([0, 1]); width = .30
    a = [data["observed_day2"], data["fixed_day2"]]
    b = [data["observed_day7"], data["fixed_day7"]]
    ax.bar(x-width/2, a, width, color=DAY2, label="Day 2")
    ax.bar(x+width/2, b, width, color=DAY7, label="Day 7")
    top = max(a+b)*1.23
    for xs, vals in [(x-width/2, a), (x+width/2, b)]:
        for xx, val in zip(xs, vals):
            digits = 3 if near_zero and 0 < val < .1 else 2
            ax.text(xx, val+top*.025, f"{val:.{digits}f}", ha="center", va="bottom", fontsize=10.5,
                    color=DAY7 if near_zero and val < .1 else INK)
    ax.set_xticks(x, ["Actual\nmix", "Same\nmix"])
    ax.set_ylabel("Mean per-cell CP10K")
    ax.set_ylim(0, top); ax.set_xlim(-.65, 1.65)
    tidy(ax)


def figure4(evidence):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.65))
    fig.subplots_adjust(left=.105, right=.975, bottom=.25, top=.84, wspace=.60)
    nim = next(g for g in evidence["genes"] if g["label"] == "NimB2")
    grouped_means(axes[0], nim)
    axes[0].set_title("A  Reweighting NimB2", loc="left", weight="bold", pad=10)
    axes[0].legend(loc="upper center", bbox_to_anchor=(.5, -.26), ncol=2, frameon=False, handlelength=1.2, columnspacing=1)
    ax = axes[1]
    for y, g in zip([1, 0], evidence["genes"]):
        c, w = g["mixture"], g["within"]
        ax.barh(y, c, height=.45, color=MIX, label="Mixture C" if y == 1 else None)
        ax.barh(y, w, left=c, height=.45, color=WITHIN, label="Within W" if y == 1 else None)
        if c < 1:
            ax.text(c/2, y+.30, f"{c:.2f}", ha="center", fontsize=10.5, color="#A55119", weight="bold")
        else:
            ax.text(c/2, y, f"{c:.2f}", ha="center", va="center", fontsize=10.5, color="white", weight="bold")
        ax.text(c+w/2, y, f"{w:.2f}", ha="center", va="center", fontsize=10.5, color="white", weight="bold")
    ax.set_yticks([1, 0], [g["label"] for g in evidence["genes"]])
    ax.set(xlim=(0, 5.4), ylim=(-.5, 1.55), xticks=[0, 2, 4])
    ax.set_xlabel("Mean increase (CP10K)")
    ax.set_title("B  Change components", loc="left", weight="bold", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(.45, -.26), ncol=2, frameon=False, handlelength=1, handletextpad=.4, columnspacing=.7)
    tidy(ax, "x")
    return fig


def figure5(digestion, rows):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.35), gridspec_kw={"width_ratios": [.9, 1.1]})
    fig.subplots_adjust(left=.105, right=.975, top=.86, bottom=.20, wspace=.83)
    grouped_means(axes[0], digestion, near_zero=True)
    axes[0].set_title("A  Midgut mean", loc="left", weight="bold", pad=9)
    names = {
        "Enterocyte": "Enterocytes", "Enterocyte_like_1": "EC-like 1",
        "Enterocyte_like_2": "EC-like 2", "Enteroendocrine_cell_Orco": "EE-Orco",
        "Intestinal_stem_cell_enteroblast": "ISC/EB", "Visceral_muscle_cell_1": "Muscle 1",
    }
    profiles = [{"mean_day2": float(r["mean_day2"]), "mean_day7": float(r["mean_day7"])} for r in rows]
    profile_bars(axes[1], profiles)
    axes[1].set_yticks(range(6), [names[r["cell_type"]] for r in rows])
    axes[1].set_xticks([0, 5, 10, 15])
    axes[1].set_xlim(0, 17)
    axes[1].set_title("B  Six reference types", loc="left", weight="bold", pad=9)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.55, .025))
    return fig


CAPTIONS = {
    "design": "Figure 1. Source experiment and sampling unit. At days 2 and 7 after an artificial rabbit erythrocyte meal, seven female mosquitoes supplied paired midgut and abdominal fat-body preparations. Tissues were pooled separately, producing four separate libraries but only one pool per tissue and day. Numbers beside tubes are author-retained cells after quality control. The feeder is a generic illustration rather than an exact reconstruction of Hemotek hardware; feeder mosquitoes do not represent additional sampled individuals. Both endpoints follow feeding, and no unfed control was included.",
    "atlas": "Figure 2. Full fat-body atlas and restricted composition comparison. (A) All 27,726 retained cells at their saved, unintegrated UMAP coordinates. Sixteen author labels are grouped into nine display classes; orange outlines emphasize granulocytes and are not statistical or classification boundaries. The left region is predominantly day 7 and the right day 2, with one day-2 oenocyte in the left region. Day and library effects cannot be separated. (B) Granulocyte fractions within eleven reference types represented by at least 100 cells on each day: 1,129/13,233 and 2,554/13,915. These are captured fractions, not absolute tissue cell numbers.",
    "profiles": "Figure 3. Expression within selected fat-body reference types. Bars show linear mean per-cell host CP10K, including cells with zero detected counts, for NimB2 and VLG-1 in granulocytes and trophocytes 1 and 2. The gene panels have different horizontal scales. These three types are displayed for clarity; all eleven shared types enter the accounting. Means describe one pooled library per day and do not establish independent biological replication or significant temporal differential expression.",
    "components": "Figure 4. Similar total increases have different components. (A) NimB2 mean CP10K under the captured mixture and under common type proportions. Each type receives its average proportion across days, so both endpoints are reweighted. (B) The observed day-7 minus day-2 difference is exactly the sum of the symmetric mixture term C and within-type term W: NimB2, 3.09 + 1.78 = 4.87; VLG-1, 0.61 + 3.77 = 4.38. All eleven original reference types contribute to the linear-mean calculation, not granulocytes alone. These are descriptive accounting terms, not causal effects; within-type changes may contain unresolved substate and library differences. Values are rounded; components are calculated using full-precision estimates.",
    "digestion": "Figure 5. A digestive comparator in the midgut. (A) Lipase1 mean CP10K falls from 11.38195 to 0.01143 under observed mixtures and from 11.15515 to 0.01176 under common type proportions. (B) Type-specific means across the six shared reference types (6,876 day-2 and 6,497 day-7 cells). EC, enterocyte; EE, enteroendocrine; ISC/EB, intestinal stem cell/enteroblast; Muscle 1, visceral muscle cell 1. The total change of −11.37 comprises a small net mixture term C = −0.23 and W = −11.14 CP10K. Relative RNA is measured, not lipase protein or enzyme activity, and the comparison does not establish a causal time response. Values are rounded; components are calculated using full-precision estimates.",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output-dir", type=Path, default=Path("results/report_v9"))
    args = parser.parse_args(); root = args.root.resolve()
    out = args.output_dir if args.output_dir.is_absolute() else root/args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    sources = [
        "assets/feedback_v7/large_cup_three_feeding.png", "assets/feedback_v7/pool_7_females.png",
        "provenance/evidence_v5_data.json", "provenance/story_v3_data.json", "provenance/digestion_v6_data.json",
        "provenance/atlas_v7_data.json", "provenance/atlas_v8_label_audit.json",
        "results/evidence_v7/fatbody_all_cells_umap.csv.gz", "results/evidence_v5/all_11_type_accounting.csv",
        "results/evidence_v6/lipase1_six_type_accounting.csv",
    ]
    evidence = load_json(root/"provenance/evidence_v5_data.json")
    story = load_json(root/"provenance/story_v3_data.json")
    digestion = load_json(root/"provenance/digestion_v6_data.json")
    atlas = load_json(root/"provenance/atlas_v7_data.json")
    audit = load_json(root/"provenance/atlas_v8_label_audit.json")
    rows = read_csv(root/"results/evidence_v6/lipase1_six_type_accounting.csv")
    assert len(rows) == 6 and atlas["n_plotted_cells"] == 27726
    assert all(abs(g["mixture"]+g["within"]-g["observed_change"]) < 1e-9 for g in evidence["genes"])
    assert abs(digestion["mixture"]+digestion["within"]-digestion["observed_change"]) < 1e-9
    fat_rows = read_csv(root/"results/evidence_v5/all_11_type_accounting.csv")
    for result, source_rows, n in [(g, [r for r in fat_rows if r["gene_id"] == g["gene_id"]], 11) for g in evidence["genes"]] + [(digestion, rows, 6)]:
        assert len(source_rows) == n
        for day in (2, 7):
            p = np.array([float(r[f"proportion_day{day}"]) for r in source_rows])
            mean = np.array([float(r[f"mean_day{day}"]) for r in source_rows])
            weights = np.array([(float(r["proportion_day2"])+float(r["proportion_day7"]))/2 for r in source_rows])
            assert abs(p.sum()-1) < 1e-9
            assert abs((p*mean).sum()-result[f"observed_day{day}"]) < 1e-8
            assert abs((weights*mean).sum()-result[f"fixed_day{day}"]) < 1e-8
        assert abs(sum(float(r["composition_contribution"]) for r in source_rows)-result["mixture"]) < 1e-8
        assert abs(sum(float(r["within_type_contribution"]) for r in source_rows)-result["within"]) < 1e-8
    specs = [
        ("design", "figure1_experimental_design", lambda: figure1(root)),
        ("atlas", "figure2_fatbody_atlas_composition", lambda: figure2(root, atlas, audit, story)),
        ("profiles", "figure3_within_type_expression", lambda: figure3(evidence)),
        ("components", "figure4_expression_components", lambda: figure4(evidence)),
        ("digestion", "figure5_midgut_lipase1", lambda: figure5(digestion, rows)),
    ]
    manifest = {"purpose": "Five print figures for the current composition-versus-within-type report", "print_width_inches": WIDTH,
                "png_dpi": 300, "new_analysis_performed": False, "p_values_or_biological_CIs_added": False,
                "minimum_native_text_font_points": 10.0, "source_accounting_identity_checks": "PASS for all eleven fat-body types and six midgut types",
                "atlas_replot": "Same saved coordinates and source labels; nine-group legend and selected granulocyte callouts for print readability; no embedding or annotation change.",
                "figures": [], "source_files": []}
    for number, (key, stem, make) in enumerate(specs, 1):
        fig = make(); fig.canvas.draw()
        sizes = [t.get_fontsize() for t in fig.findobj(Text) if t.get_text().strip() and t.get_visible()]
        assert min(sizes) >= 10, (stem, min(sizes))
        renderer = fig.canvas.get_renderer()
        clipped = []
        for t in fig.findobj(Text):
            if t.get_text().strip() and t.get_visible():
                box = t.get_window_extent(renderer)
                if box.x0 < -1 or box.y0 < -1 or box.x1 > fig.bbox.width+1 or box.y1 > fig.bbox.height+1:
                    clipped.append(t.get_text())
        assert not clipped, (stem, "text outside fixed figure bounds", clipped)
        for ext in ["png", "svg"]:
            fig.savefig(out/f"{stem}.{ext}", dpi=300, facecolor="white")
        manifest["figures"].append({"number": number, "key": key,
            "png": str((out/f"{stem}.png").relative_to(root)), "svg": str((out/f"{stem}.svg").relative_to(root)),
            "size_inches": [float(x) for x in fig.get_size_inches()], "minimum_font_points": min(sizes),
            "caption": CAPTIONS[key]})
        plt.close(fig)
    manifest["source_files"] = [{"path": p, "sha256": hashlib.sha256((root/p).read_bytes()).hexdigest()} for p in sources]
    (out/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
    (out/"captions.txt").write_text("\n\n".join(CAPTIONS[k] for k, _, _ in specs)+"\n", encoding="utf-8")
    print(json.dumps({"status": "generated", "figures": 5, "output": str(out.relative_to(root)), "width_inches": WIDTH, "png_dpi": 300}))


if __name__ == "__main__":
    main()
