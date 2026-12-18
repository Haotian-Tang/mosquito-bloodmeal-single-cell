"""Build the offline Chinese guide for the labeled-atlas v8 presentation.

Uses only the standard library. Run after the v8 presentation builder so
the authoritative timing JSON and main-slide previews are available. This
builder reads analyses and slides; its only output is the requested guide HTML.
"""

from __future__ import annotations

import argparse
import base64
from collections import Counter
import csv
import gzip
import html
import json
import math
from pathlib import Path
import re


CSS = """
body{max-width:940px;margin:40px auto;padding:0 25px;font-family:system-ui,-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;font-size:17px;line-height:1.8;color:#222;background:#fff}
h1{font-size:29px;line-height:1.5;margin:0 0 12px}h2{font-size:23px;margin:36px 0 12px}h3{font-size:19px;margin:25px 0 7px}p{margin:11px 0}a{color:#174c76}nav{font-size:15px;margin:18px 0}nav a{display:inline-block;white-space:nowrap;margin-right:18px}table{border-collapse:collapse;width:100%;font-size:15px;margin:15px 0}th,td{border:1px solid #ccc;padding:9px 12px;text-align:left;vertical-align:top}th{background:#f1f1f1}.table-wrap{overflow-x:auto}figure{margin:20px 0 12px}figure img{display:block;width:100%;height:auto;border:1px solid #ddd}figcaption,.small{font-size:14px;color:#555}blockquote{margin:12px 0;padding-left:18px;border-left:2px solid #ccc;font-family:Georgia,"Times New Roman",serif;font-size:18px;line-height:1.65}code,pre{font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:14px}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f5f5f5;padding:14px;line-height:1.65}.formula{font-size:16px;white-space:pre-wrap;overflow-wrap:anywhere}dt{font-weight:650;margin-top:22px}dd{margin:8px 0 18px}li{margin:5px 0}.english{font-family:Georgia,"Times New Roman",serif}
@media print{body{max-width:none;margin:0;padding:0;font-size:11pt;line-height:1.55}h1{font-size:18pt}h2{font-size:15pt;margin-top:22px}h3{font-size:12pt}nav{display:none}h2,h3{break-after:avoid}figure,tr,blockquote{break-inside:avoid}blockquote{font-size:11pt}a{color:inherit}pre{font-size:9pt}}
"""


def explanatory_sections(data: dict) -> list[tuple[str, str, list[str]]]:
    """Keep the explanation student-facing; read numerical results from data."""
    d2, d7 = data["day2"], data["day7"]
    genes = {g["label"]: g for g in data["genes"]}
    n, v = genes["NimB2"], genes["VLG-1"]
    return [
        ("question", "这个项目到底问什么？", [
            "吸血后，蚊子既要消化血餐、为卵提供营养，也要维持防御。研究问题是：Day 2 到 Day 7 的 RNA 变化，反映的是细胞比例，还是同类细胞内部的表达变化？主例是脂肪体制备中的 NimB2 与 VLG-1，另用中肠消化基因 Lipase1 作对照。单细胞数据让我们把这两部分分开，不把整体 RNA 增加直接解释为每个细胞都更活跃。",
            "中肠负责血液消化和局部防御；腹部脂肪体参与营养代谢、卵黄蛋白合成和全身防御。新版主讲聚焦脂肪体制备，因为其中同时捕获了代谢细胞和免疫粒细胞。这里的脂肪体样本也包含附着的腹部组织，并非纯化后的脂肪体细胞。",
        ]),
        ("design", "数据从哪里来，实验怎样做？", [
            "原研究用膜饲喂器提供兔红细胞血餐。新版放大通用饲喂杯，杯沿蚊子是喂食示意，不重建 Hemotek 的具体硬件或朝向。两天各画七只取材蚊子，表示 D2、D7 各取七只雌蚊；每只提供配对中肠和脂肪体，按组织分别混池，共四个文库、十四只蚊子。喂食杯上的示意蚊子不是额外取材个体。质控后保留 42,173 个细胞，两个时间点不跟踪同一只蚊子，也没有未吸血对照。",
            "七只蚊子混池后只得到一个被测样本，不是七个独立生物学重复。很多细胞能刻画这个池，却不能估计不同蚊子池之间的变异。因此两天的差异也可能包含取样、制备和文库差异，不能据此确立可重复的时间效应。",
        ]),
        ("method", "我们怎样把细胞构成和类型内变化分开？", [
            "先读取公开整数 counts 和作者细胞标签，恢复发表图谱保留的细胞，再计算每个细胞的 CP10K：某基因 UMI 除以该细胞全部宿主基因 UMI，再乘一万。它是相对表达单位；0 表示该细胞中没有检测到该基因，不表示静息状态被设成零。",
            "脂肪体分析限定两天都至少有一百个细胞的十一种参考类型；中肠 Lipase1 单独使用六种共同类型。在各自组织范围内，计算类型内线性 CP10K 均值，再按捕获比例加权。把两天的平均类型比例作为共同权重，就能问：若细胞构成相同，还剩多少表达差异？",
            "总体均值差可以精确写成构成项 C 加类型内项 W。C 使用比例差和两天类型均值的平均值；W 使用类型内表达差和两天比例的平均值。两项相加正好等于观察到的均值差。这是对数据的对称算术拆分，不是因果解释，也不证明 W 是纯粹的细胞内调控：参考类型内部还可能混有未拆分的状态。",
        ]),
        ("finding", "这次讲哪些结果？", [
            f"第4页 UMAP 展示全部 27,726 个脂肪体细胞，并把类型名直接放在相应区域旁。图中强调粒细胞，九个较宽的颜色类只是对原十六种标签的显示合并；同一类占多个空间块，不等于发现新亚型。右侧柱图仍用十一种共同类型：D2 为 {d2['granulocytes']:,}/{d2['cells']:,}，D7 为 {d7['granulocytes']:,}/{d7['cells']:,}，捕获比例 {d2['granulocyte_percent']:.2f}% → {d7['granulocyte_percent']:.2f}%。",
            "第5页看三种重点类型中两个基因的均值；计算仍使用全部十一种共同类型。粒细胞是免疫相关血细胞，trophocyte 参与营养处理，这些细胞角色放在讲稿中解释。第6页只用 NimB2 的分组柱图，分别比较实际构成与固定构成下的 D2、D7，再用右侧减法说明 1.78 和 3.09。",
            f"第7页总结总体增量相近的两个基因。NimB2 增加 {n['observed_change']:.2f} CP10K，其中 C 为 {n['mixture']:.2f}，W 为 {n['within']:.2f}；VLG-1 增加 {v['observed_change']:.2f}，其中 C 为 {v['mixture']:.2f}，W 为 {v['within']:.2f}。前者对细胞构成更敏感，后者主要保留为同参考类型内的变化。NimB2 不是粒细胞专属，不能把全部 C 都归给粒细胞。",
            "第8页加入中肠 Lipase1。它的 RNA 在 D7 明显降低，固定构成后降幅仍几乎保留，为同一分析方法提供一个下降方向的比较案例。第9页归纳：不同基因的主要来源不同。技术深度匹配检查测量影响，没有增加生物学重复；不能断言免疫增强、酶活性变化或体内绝对数量改变。",
        ]),
        ("scope", "这和复现原文、之前的探索是什么关系？", [
            "恢复数据、沿用参考细胞类型和 UMAP 属于原图谱的复现基础；细胞构成与类型内表达拆分是我们追加的量化问题，中期已做构成探索，新版用两个例子讲清它的生物学含义。更早的粒细胞亚群、关联和外部比较仍是探索背景，不作为这版主讲的结论。",
            "之前的 Cuticle 标签指 AAEL015163 这个角质层相关基因，不是一个名叫 Cuticle 的细胞类型。原文已描述相关粒细胞异质性；新版不讲这段，是因为它偏离当前的构成与类型内表达主问题。新版也不把 MA、UMAP、DESeq2 和 volcano 当作同一种方法：前两者帮助展示数据，DESeq2 是计数统计模型，volcano 是需要有效检验结果的图。",
        ]),
    ]


def primer_html(data: dict) -> str:
    """A direct reading aid before the longer project explanation."""
    d2, d7 = data["day2"], data["day7"]
    genes = {g["label"]: g for g in data["genes"]}
    n, v = genes["NimB2"], genes["VLG-1"]
    return f'''
<h2 id="primer">先弄清问题，再看第4至9页怎样连起来</h2>
<p><strong>研究问题：</strong>Day 2 到 Day 7 的 RNA 变化，来自捕获细胞类型比例的变化，还是同类细胞内部的表达变化？<span lang="en">Do RNA changes from day 2 to day 7 reflect cell proportions or expression within cell types?</span></p>
<div class="table-wrap"><table><thead><tr><th>器官</th><th>在吸血后的主要作用</th></tr></thead><tbody>
<tr><td>中肠 Midgut</td><td>消化血餐、吸收营养，同时提供局部防御。</td></tr>
<tr><td>脂肪体 Fat body</td><td>处理和储存营养、合成卵黄蛋白，并参与全身性防御。</td></tr>
</tbody></table></div>
<p><strong>为什么比较这两个时间点？</strong>D2 接近消化完成，卵黄蛋白合成逐渐减弱；D7 是较晚的组织稳态阶段。原实验没有提供产卵条件，也没有未吸血对照，所以这不是“吸血前后”或“静息为零”的比较。这些生理阶段是作者的取样依据，不能用来证明所有观察差异都由时间造成。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/">Vial et al. 原文与实验方法</a></p>
<p><strong>第4页：先分清位置、日期与计算范围。</strong>UMAP 画出全部 <strong>27,726</strong> 个脂肪体细胞，直接标出宽类别名称并强调粒细胞区域。日期区域来自原始坐标核对，详见下一节；空间分离本身不能证明连续轨迹、分化或时间因果。整页右侧的比例柱图仍用十一种共同参考类型，分母为 <strong>{d2['cells']:,}</strong> 和 <strong>{d7['cells']:,}</strong>，比例 {d2['granulocyte_percent']:.2f}% → {d7['granulocyte_percent']:.2f}%。不能将这个比例直接乘 UMAP 的全部细胞数。</p>
<p><strong>第5页：看同类型内部的表达。</strong>在粒细胞和两种 trophocyte（营养细胞）里，NimB2 与 VLG-1 的均值怎样变？这页只展示三种重点类型中的表达，构成比例在第4页和配套表中另行查看。实际求和仍包括全部十一种类型，不是只根据这三种类型重算一个新范围。</p>
<p><strong>第6页：用 NimB2 柱图看重新加权。</strong>Actual mix 一组为观察均值 {n['observed_day2']:.2f} → {n['observed_day7']:.2f}；Same mix 一组为固定构成后的 {n['fixed_day2']:.2f} → {n['fixed_day7']:.2f} CP10K。每组比较 D2 与 D7，不再把两个基因的折线放在一起。两天都重新加权，因此固定后的 D2 不能当成原来的 D2 基线。</p>
<p><strong>第7页归纳两项。</strong>NimB2 的构成项为 +{n['mixture']:.2f}，类型内项为 +{n['within']:.2f}；VLG-1 分别为 +{v['mixture']:.2f} 和 +{v['within']:.2f} CP10K。两种来源都有，但因基因而异。这里“更多细胞”只指捕获比例更高，“更多 RNA”只指相对表达更高；类型内项还可能含未拆分状态和文库差异。</p>
<p><strong>第8页加入 Lipase1，第9页收束。</strong>Lipase1 是脂质分解相关酶基因，用来比较另一个组织、另一种变化方向。它在固定细胞构成后仍明显下降，说明构成变化不足以解释这个例子的总降幅。这与消化阶段的变化相符，但 RNA 测量不等于酶活性检测，也不能证明时间本身造成了变化。</p>
'''


def derivation_html(data: dict) -> str:
    """Show how the two NimB2 bar segments follow from common weights."""
    n = next(g for g in data["genes"] if g["label"] == "NimB2")
    avg_fraction = (data["day2"]["granulocyte_percent"] + data["day7"]["granulocyte_percent"]) / 2
    return f'''
<h2 id="derivation">NimB2 的 3.09 和 1.78 究竟怎么算？</h2>
<ol>
<li><strong>先固定十一种类型的权重。</strong>每种类型都取两天比例的平均值：p̄ = (p₂ + p₇) / 2。例如粒细胞的共同权重为 ({data['day2']['granulocyte_percent']:.5f}% + {data['day7']['granulocyte_percent']:.5f}%) / 2 ≈ {avg_fraction:.5f}%，即约 {avg_fraction:.2f}%。不是只固定粒细胞；另外十种类型也各有自己的共同权重，十一项之和为 100%。</li>
<li><strong>两天都用这套权重。</strong>对每一天，把各类型的平均 CP10K 乘以共同权重，再将十一项相加。NimB2 固定后的 D2 均值约为 {n['fixed_day2']:.6f}，D7 约为 {n['fixed_day7']:.6f}。因此固定构成后的差值 W ≈ {n['within']:.6f}，图中显示为 <strong>{n['within']:.2f}</strong>。D2 也被重加权，不能拿观察 D2 的 {n['observed_day2']:.2f} 直接作这个减法的基线。</li>
<li><strong>从观察总增量减去 W。</strong>观察均值 {n['observed_day2']:.6f} → {n['observed_day7']:.6f}，总增量 Δ ≈ {n['observed_change']:.6f}。用未舍入值计算 Δ − W，得到构成项 C ≈ {n['mixture']:.6f}，图中显示为 <strong>{n['mixture']:.2f}</strong>。</li>
</ol>
<p>这两个数不是“粒细胞产生了多少 RNA”和“每个细胞新产生了多少 RNA”的直接测量。它们是在选定的对称共同权重下，对整体相对表达变化的精确算术拆分，不是唯一的生物学原因；其他标准化权重回答的是另一个比较问题。上面的小数已舍入，实际计算先保留完整精度，最后才显示 3.09 和 1.78。</p>
'''


def gene_background_html() -> str:
    return '''
<h2 id="genes">三个基因各代表什么？</h2>
<div class="table-wrap"><table><thead><tr><th>基因</th><th>简短解释</th><th>本项目怎样使用</th></tr></thead><tbody>
<tr><td>NimB2</td><td>血细胞相关标记。</td><td>观察一个在粒细胞中较高表达的标记，整体均值有多少受捕获构成影响；不称粒细胞专属。</td></tr>
<tr><td>VLG-1</td><td>Vago-like 基因，与应激及病毒相互作用有关。</td><td>比较一个在多类细胞中表达的基因；表达增加不能直接解释为抗病毒增强。</td></tr>
<tr><td>Lipase1</td><td>脂质分解相关酶基因。</td><td>加入中肠消化相关 RNA 下降的案例；这里没有测蛋白或酶活性。</td></tr>
</tbody></table></div>
<p>VLG-1 的功能表述依据 <a href="https://doi.org/10.1186/s12915-025-02325-5">Couderc et al. (2025)</a>：该研究涉及氧化应激与病毒相互作用，并不支持把埃及伊蚊 VLG-1 简称为已确定的抗病毒激活因子或 JAK-STAT 开关。</p>
'''


def validate_atlas(atlas: dict, mapping_rows: list[dict], points: list[dict], story: dict) -> None:
    """Verify the full map and restricted bar have the advertised scopes."""
    assert atlas["n_plotted_cells"] == len(points) == 27726
    assert atlas["n_source_labels"] == len(atlas["labels"]) == len(mapping_rows) == 16
    assert atlas["n_visual_groups"] == len(atlas["groups"]) == 9
    assert atlas["visual_grouping_only"] is True and atlas["all_cells_plotted_once"] is True
    assert atlas["day_counts"] == {"2": 13400, "7": 14326}
    labels = {x["author_cell_type"]: x for x in atlas["labels"]}
    groups = {x["display_group"]: x for x in atlas["groups"]}
    assert len({p["cell_barcode"] for p in points}) == 27726
    for row in mapping_rows:
        source = labels[row["author_cell_type"]]
        for key in ("n_day2", "n_day7", "n_total"):
            assert int(row[key]) == source[key]
        assert row["display_group"] == source["display_group"]
        assert row["display_color"] == source["display_color"]
    point_counts = Counter()
    group_counts = Counter()
    for p in points:
        source = labels[p["author_cell_type"]]
        assert p["display_group"] == source["display_group"]
        assert p["display_color"] == source["display_color"]
        assert math.isfinite(float(p["UMAP1"])) and math.isfinite(float(p["UMAP2"]))
        point_counts[(p["author_cell_type"], int(p["day"]))] += 1
        group_counts[(p["display_group"], int(p["day"]))] += 1
    for name, source in labels.items():
        assert point_counts[(name, 2)] == source["n_day2"]
        assert point_counts[(name, 7)] == source["n_day7"]
        assert source["n_day2"] + source["n_day7"] == source["n_total"]
    for name, source in groups.items():
        assert group_counts[(name, 2)] == source["n_day2"]
        assert group_counts[(name, 7)] == source["n_day7"]
        assert source["n_day2"] + source["n_day7"] == source["n_total"]
    assert labels["Hemocyte_Granulocyte"]["display_group"] == "Granulocytes"
    assert labels["Hemocyte_Oenocytoid"]["display_group"] == "Oenocytoids"
    assert labels["Oenocyte"]["display_group"] == labels["Oenocyte_like"]["display_group"] == "Oenocytes"
    common_types = atlas["granulocyte_bar"]["common_types"]
    assert len(common_types) == len(set(common_types)) == 11
    for b in atlas["granulocyte_bar"]["values"]:
        day = b["day"]
        d = story[f"day{day}"]
        assert sum(point_counts[(label, day)] for label in common_types) == d["cells"] == b["common_11_type_cells"]
        assert point_counts[("Hemocyte_Granulocyte", day)] == d["granulocytes"] == b["granulocyte_cells"]
        assert abs(b["captured_fraction"] - d["granulocytes"] / d["cells"]) < 1e-12


def atlas_scope_html(atlas: dict, story: dict) -> str:
    """Explain the two visual scopes without changing the analytical labels."""
    e = html.escape
    d2, d7 = story["day2"], story["day7"]
    parts = ['<h2 id="atlas-scope">第4页：全图谱与比例柱图分别在看什么？</h2>',
             '<div class="table-wrap"><table><thead><tr><th>内容</th><th>范围</th><th>用途</th></tr></thead><tbody>',
             f'<tr><td>左侧 UMAP</td><td>全部 {atlas["n_plotted_cells"]:,} 个脂肪体细胞；D2 {atlas["day_counts"]["2"]:,}，D7 {atlas["day_counts"]["7"]:,}。</td><td>展示完整图谱和不同参考类型的位置。</td></tr>',
             f'<tr><td>右侧比例柱图</td><td>十一种共同类型；D2 {d2["cells"]:,}，D7 {d7["cells"]:,}。</td><td>与后面表达拆分保持同一范围；粒细胞比例 {d2["granulocyte_percent"]:.2f}% → {d7["granulocyte_percent"]:.2f}%。</td></tr>',
             '</tbody></table></div>',
             f'<p>UMAP 沿用已保存的坐标，没有重算或整合。原始 {atlas["n_source_labels"]} 种作者标签全部保留，主图用 {atlas["n_visual_groups"]} 个较宽的颜色组便于读图：Trophocyte 1–4 合并着色、Yolk cell 1–4 合并着色，Oenocyte 与 Oenocyte-like 合并着色。Granulocytes、Oenocytoids 和 Oenocytes 仍分别显示，不能把 Oenocytes 与名称相近的 Oenocytoids 混为一类。</p>',
             '<p>新版把组名放在相应位置旁；同一组可占多个空间块，重复名称只帮助定位，不表示新增亚群。强调粒细胞的橙色圈也只是视觉辅助，不是新的分类边界或置信区间。比例柱图、NimB2/VLG-1 均值和 C/W 仍使用原始参考类型，没有把分析范围改成九类，也没有新增注释。</p>',
             '<details><summary>查看九个显示颜色组及完整标签来源</summary>',
             '<div class="table-wrap"><table><thead><tr><th>显示组</th><th>D2细胞数</th><th>D7细胞数</th><th>合计</th></tr></thead><tbody>']
    for group in atlas["groups"]:
        values = [group["display_group"], *[f"{group[k]:,}" for k in ("n_day2", "n_day7", "n_total")]]
        parts.append("<tr>" + "".join("<td>" + e(x) + "</td>" for x in values) + "</tr>")
    parts += ['</tbody></table></div>',
              '<p><a href="../results/evidence_v7/fatbody_author_label_display_mapping.csv">十六种原标签与九个显示组的对应表</a>；<a href="../results/evidence_v7/fatbody_full_atlas_16_labels.png">保留十六种标签颜色的完整图谱</a>。</p></details>']
    return "\n".join(parts)


def validate_label_audit(audit: dict, points: list[dict], atlas: dict) -> None:
    """Check day headings and leader targets against original exported cells."""
    assert audit["n_plotted_cells"] == atlas["n_plotted_cells"] == len(points) == 27726
    assert audit["status"] == "PASS"
    assert audit["original_labels"] == 16 and audit["display_groups"] == 9
    assert audit["all_cells_plotted_once"] is True and audit["embedding_recomputed"] is False
    assert audit["embedding_integrated"] is False and audit["coordinates_changed"] is False
    assert audit["all_nine_groups_labeled"] is True
    assert audit["all_group_day_combinations_labeled"] is True
    orientation = audit["region_orientation"]
    assert orientation["left"].replace(" ", "") == "PredominantlyDay7"
    assert orientation["right"].replace(" ", "") == "PredominantlyDay2"
    cut = float(orientation["cut_UMAP1"])
    counts = Counter(("left" if float(p["UMAP1"]) < cut else "right", int(p["day"])) for p in points)
    assert counts == Counter({("left", 7): 14326, ("left", 2): 1, ("right", 2): 13399})
    assert orientation["left_counts"] == {"Day2": 1, "Day7": 14326}
    assert orientation["right_counts"] == {"Day2": 13399, "Day7": 0}
    exception = [p for p in points if float(p["UMAP1"]) < cut and int(p["day"]) == 2]
    assert len(exception) == 1 and exception[0]["author_cell_type"] == "Oenocyte"
    lookup = {p["cell_barcode"]: p for p in points}
    assert len({t["label_id"] for t in audit["label_targets"]}) == len(audit["label_targets"])
    for target in audit["label_targets"]:
        p = lookup[target["target_cell_barcode"]]
        assert p["display_group"] == target["display_group"]
        assert int(p["day"]) == int(target["day"])
        assert p["author_cell_type"] == target["source_author_label"]
        assert abs(float(p["UMAP1"]) - float(target["target_x"])) < 1e-5
        assert abs(float(p["UMAP2"]) - float(target["target_y"])) < 1e-5
    assert {h["day"] for h in audit["granulocyte_highlights"]} == {2, 7}
    assert all(h["display_group"] == "Granulocytes" for h in audit["granulocyte_highlights"])


def orientation_html(audit: dict, points: list[dict]) -> str:
    cut = float(audit["region_orientation"]["cut_UMAP1"])
    counts = Counter(("left" if float(p["UMAP1"]) < cut else "right", int(p["day"])) for p in points)
    return f'''
<h3>UMAP 内部究竟哪边是 Day 2、哪边是 Day 7？</h3>
<p><strong>在 UMAP 内部，左侧主区域以 Day 7 为主，右侧主区域以 Day 2 为主。</strong>我们保留原始坐标方向，没有把图翻转。整页右边的比例柱图仍按 Day 2、Day 7 排列；不要把柱图的左右顺序当成 UMAP 的空间顺序。</p>
<p>这个方向已经按细胞元数据核对。以 UMAP1 = {cut:.7f} 划分主区域，左侧有 {counts[('left', 7)]:,} 个 D7 细胞及 {counts[('left', 2)]} 个 D2 细胞，右侧有 {counts[('right', 2)]:,} 个 D2 细胞。那个 D2 例外的原始标签是 Oenocyte，所以日期标题表示主区域，并不是说每个点都能被一刀严格分到自己的日期侧。</p>
<p>每天只有一个混池文库，因此 <strong>day 与 library 重合</strong>。未整合 UMAP 的空间分离可能同时包含生物差异和文库差异，不能当作连续轨迹、细胞分化、调控方向或时间因果效应的证据。图上的宽类名称及粒细胞强调仅帮助定位；同组的多个空间块没有被重新命名成新亚型。</p>
'''


def validate_digestion(data: dict, rows: list[dict], draws: list[dict]) -> None:
    assert data["gene_id"] == "AAEL012340"
    assert len(rows) == data["common_types"] == 6
    assert set(data["reference_types"]) == {x["cell_type"] for x in rows}
    assert (data["day2_cells"], data["day7_cells"]) == (6876, 6497)
    for day in (2, 7):
        assert abs(sum(float(x[f"proportion_day{day}"]) for x in rows) - 1) < 1e-9
        observed = sum(float(x[f"proportion_day{day}"]) * float(x[f"mean_day{day}"]) for x in rows)
        fixed = sum((float(x["proportion_day2"]) + float(x["proportion_day7"])) / 2 * float(x[f"mean_day{day}"]) for x in rows)
        assert abs(observed - data[f"observed_day{day}"]) < 1e-8
        assert abs(fixed - data[f"fixed_day{day}"]) < 1e-8
    assert abs(sum(float(x["composition_contribution"]) for x in rows) - data["mixture"]) < 1e-8
    assert abs(sum(float(x["within_type_contribution"]) for x in rows) - data["within"]) < 1e-8
    assert abs(data["observed_day7"] - data["observed_day2"] - data["observed_change"]) < 1e-8
    assert abs(data["mixture"] + data["within"] - data["observed_change"]) < 1e-8
    assert len(draws) == data["depth_draws"] == 10
    assert data["within_decline_preserved_in_all_depth_draws"] is True
    for d in draws:
        assert d["eligible_gene"].lower() == "true"
        assert float(d["observed_log2_ratio"]) < 0 and float(d["standardized_log2_ratio"]) < 0
        assert float(d["within_type_component"]) < 0
        assert abs(float(d["within_type_component"])) > abs(float(d["composition_component"]))
    qualifying = {(int(x["target"]), int(x["day"])): int(x["included_cells"]) for x in data["coverage"]}
    assert qualifying[(0, 2)] == 6876 and qualifying[(1000, 2)] == 1664


def digestion_html(data: dict) -> str:
    return f'''
<h2 id="digestion">第8页：用 Lipase1 比较一个消化相关下降案例</h2>
<p>这次把同一套方法用于中肠的 {data['common_types']} 种共同类型，D2 有 {data['day2_cells']:,} 个细胞，D7 有 {data['day7_cells']:,} 个细胞。它与脂肪体十一类型范围分开计算，没有把两个组织混池或合并权重。</p>
<div class="table-wrap"><table><thead><tr><th>Lipase1 均值（CP10K）</th><th>D2</th><th>D7</th></tr></thead><tbody>
<tr><td>Actual mix：各天实际捕获构成</td><td>{data['observed_day2']:.5f}</td><td>{data['observed_day7']:.5f}</td></tr>
<tr><td>Same mix：各类型两天平均比例</td><td>{data['fixed_day2']:.5f}</td><td>{data['fixed_day7']:.5f}</td></tr>
</tbody></table></div>
<p>观察总变化为 {data['observed_change']:.6f}，构成项为 {data['mixture']:.6f}，类型内项为 {data['within']:.6f} CP10K。固定构成后，较大的下降仍保留，因此这个例子主要表现为同参考类型内的 RNA 降低。它与消化相关表达在较晚阶段减弱相符，但没有测量脂肪酶活性，也不能将一个基因概括为整个消化过程。</p>
<p>三个例子可以连起来理解：NimB2 的构成项较大，VLG-1 的类型内上升较大，Lipase1 则显示类型内下降较大。不同 RNA 信号需要各自拆开判断，并非所有变化都能用更多免疫细胞或统一的细胞激活解释。</p>
<p><a href="../results/evidence_v6/lipase1_six_type_accounting.csv">六类型比例、表达与逐类型贡献</a>。技术深度检查的取样范围限制见后面的 Q&amp;A。</p>
'''


def validate_evidence(story: dict, evidence: dict, rows: list[dict]) -> None:
    """Audit the new display values against all-eleven-type arithmetic."""
    assert evidence["displayed_type_count"] == 3
    selected = [x["cell_type"] for x in evidence["displayed_types"]]
    assert selected == ["Hemocyte_Granulocyte", "Trophocyte_1", "Trophocyte_2"]
    assert len(rows) == 22
    for g in story["genes"]:
        source = next(x for x in evidence["genes"] if x["gene_id"] == g["gene_id"])
        for key in ("observed_day2", "observed_day7", "fixed_day2", "fixed_day7", "observed_change", "mixture", "within"):
            assert abs(g[key] - source[key]) < 1e-10, (g["label"], key)
        group = [x for x in rows if x["gene_id"] == g["gene_id"]]
        assert len(group) == len({x["cell_type"] for x in group}) == 11
        for day in (2, 7):
            assert abs(sum(float(x[f"proportion_day{day}"]) for x in group) - 1) < 1e-10
            observed = sum(float(x[f"proportion_day{day}"]) * float(x[f"mean_day{day}"]) for x in group)
            fixed = sum((float(x["proportion_day2"]) + float(x["proportion_day7"])) / 2 * float(x[f"mean_day{day}"]) for x in group)
            assert abs(observed - g[f"observed_day{day}"]) < 1e-9
            assert abs(fixed - g[f"fixed_day{day}"]) < 1e-9
        assert abs(sum(float(x["composition_contribution"]) for x in group) - g["mixture"]) < 1e-9
        assert abs(sum(float(x["within_type_contribution"]) for x in group) - g["within"]) < 1e-9
        assert [x["cell_type"] for x in source["profiles"]] == selected
        for profile in source["profiles"]:
            row = next(x for x in group if x["cell_type"] == profile["cell_type"])
            for key in ("mean_day2", "mean_day7", "proportion_day2", "proportion_day7"):
                assert abs(float(row[key]) - profile[key]) < 1e-9
        within2 = sum(float(x["proportion_day2"]) * (float(x["mean_day7"]) - float(x["mean_day2"])) for x in group)
        within7 = sum(float(x["proportion_day7"]) * (float(x["mean_day7"]) - float(x["mean_day2"])) for x in group)
        assert abs(within2 - source["day2_reference_within_change"]) < 1e-9
        assert abs(within7 - source["day7_reference_within_change"]) < 1e-9
        assert abs((within2 + within7) / 2 - g["within"]) < 1e-9


def type_evidence_html(evidence: dict, rows: list[dict]) -> str:
    """Keep the extra numerical context outside the timed slide narrative."""
    e = html.escape
    genes = {g["label"]: g for g in evidence["genes"]}
    selected = evidence["displayed_types"]
    parts = ['<h2 id="type-evidence">第5页的表达证据与配套类型比例</h2>',
             '<div class="table-wrap"><table><thead><tr><th>类型</th><th>D2比例</th><th>D7比例</th><th>NimB2 D2→D7</th><th>VLG-1 D2→D7</th></tr></thead><tbody>']
    for cell_type in selected:
        n = next(x for x in genes["NimB2"]["profiles"] if x["cell_type"] == cell_type["cell_type"])
        v = next(x for x in genes["VLG-1"]["profiles"] if x["cell_type"] == cell_type["cell_type"])
        values = [cell_type["label"], f"{100*n['proportion_day2']:.2f}%", f"{100*n['proportion_day7']:.2f}%",
                  f"{n['mean_day2']:.2f} → {n['mean_day7']:.2f}", f"{v['mean_day2']:.2f} → {v['mean_day7']:.2f}"]
        parts.append("<tr>" + "".join("<td>" + e(x) + "</td>" for x in values) + "</tr>")
    vrows = {x["cell_type"]: x for x in rows if x["gene_label"] == "VLG-1"}
    c1 = float(vrows["Trophocyte_1"]["composition_contribution"])
    c2 = float(vrows["Trophocyte_2"]["composition_contribution"])
    cg = float(vrows["Hemocyte_Granulocyte"]["composition_contribution"])
    parts += ['</tbody></table></div>',
              '<p>表达均值单位为每细胞 CP10K。第5页绘制这三种类型中的表达；这里额外列出相应捕获比例，仍以十一种共同类型为分母，没有将三行重新归一化到 100%。NimB2 在这里展示的粒细胞中均值较高；VLG-1 在两种营养细胞中也有表达，且 D7 均值更高。因此“免疫相关基因增加”不能直接等同于“只有免疫细胞在变化”。</p>',
              f'<p>VLG-1 的净构成项较小，也不代表它不受细胞构成影响。完整拆分中，Trophocyte 1 的构成项约 {c1:+.2f}，Trophocyte 2 约 {c2:+.2f}，粒细胞约 {cg:+.2f}，存在正负抵消；全部十一项相加后才得到净值 +{genes["VLG-1"]["mixture"]:.2f}。这是为什么要保留完整类型表，而不能只看总条形图。</p>',
              '<p><a href="../results/evidence_v5/all_11_type_accounting.csv">完整十一类型：比例、均值及逐类型贡献 CSV</a>；<a href="../results/evidence_v5/all_11_type_context.png">十一类型表达背景图</a>。这些是主讲以外的配套证据。</p>']
    parts += ['<details><summary>如果换一套参考权重，1.78 还会一样吗？</summary>',
              f'<p>不会完全一样。若统一使用 D2 的类型比例，NimB2 的类型内增量为 {genes["NimB2"]["day2_reference_within_change"]:.2f}；若统一使用 D7 比例，则为 {genes["NimB2"]["day7_reference_within_change"]:.2f}。这里的对称中点权重给出 {genes["NimB2"]["within"]:.2f}。VLG-1 对应为 {genes["VLG-1"]["day2_reference_within_change"]:.2f}、{genes["VLG-1"]["day7_reference_within_change"]:.2f} 和 {genes["VLG-1"]["within"]:.2f}。这说明分解数值依赖明确选择的参考构成，不是唯一的生物学归因。</p></details>']
    return "\n".join(parts)


QA = [
    ("为什么不直接说免疫增强？", "我们测量的是免疫相关基因的相对 RNA 和捕获构成，没有免疫功能实验。不同基因还可能承担多种功能。", "We measured relative RNA and captured proportions, not immune function."),
    ("这里的 more cells 和 more mRNA 各是什么意思？", "more cells 指共同范围内某类型被捕获的比例更高；more mRNA 指每细胞归一化后的相对表达更高。两者都不是体内绝对数量。", "They mean a higher captured fraction and higher relative RNA within a type, not absolute cell or RNA counts."),
    ("UMAP 有 27,726 个细胞，为什么柱图分母更小？", "UMAP 展示完整脂肪体图谱；比例与表达拆分只保留两天都至少一百个细胞的十一种参考类型，分母是 13,233 和 13,915。Lipase1 中肠另用六种类型、6,876 和 6,497 个细胞。展示全图谱不代表改变统计范围。", "The UMAP shows the full atlas, while the bar and accounting use the restricted eleven-type compartment. The midgut comparator has its own six-type scope."),
    ("固定细胞构成究竟固定了什么，为什么 D2 也变了？", "固定的是各类型的权重，取 D2 与 D7 比例的平均值：脂肪体十一种，中肠六种，各自单独计算。两天都重新加权，所以固定后的 D2 也不等于观察到的 D2；细胞的原始表达没有被改成相同。", "Both endpoints are reweighted within each tissue's shared compartment. The fixed-mixture day-two mean is not the original day-two baseline."),
    ("为什么第5页只有三种类型，计算也只用了三种吗？", "不是。第5页突出粒细胞和两种 trophocyte，便于读图；所有观察均值、固定均值与 C/W 都使用十一种共同类型。完整类型表放在配套数据中。", "Three types are highlighted for readability; all eleven shared types are included in the calculations and companion table."),
    ("NimB2 的 1.78 和 3.09 能否用一句话说明？", "两天都固定到共同细胞构成后，NimB2 均值从 3.80094 变为 5.57918，差约 1.78；观察总增量约 4.87，减去这个类型内项，剩下约 3.09 的构成项。计算使用未舍入值。", "The common-mixture means differ by 1.78 CP10K; subtracting this within-type term from the observed 4.87 increase leaves a 3.09 mixture term."),
    ("C 和 W 是模型拟合出来的吗？", "不是。它们在线性 CP10K 均值尺度上构成一个精确恒等式：构成项加类型内项等于总体均值差；不能解读为因果贡献。", "They are terms in an exact accounting identity, not estimated causal contributions."),
    ("W 能证明同一个细胞变了吗？", "不能。两天采样不同蚊子；W 是同参考类型之间的均值差，还可能包括类型内部状态构成以及文库差异。", "Within-type change can still include unresolved substates and library differences; individual cells were not followed over time."),
    ("为什么不做 t test、DESeq2 或 memento？", "问题在于每个组织每天只有一个独立混池文库。把细胞当成独立蚊子池会形成伪重复；这些工具不能凭空补足样本间变异。这里不做群体时间效应的显著性结论。", "There is only one independent pooled library per tissue and day. A cell-level test cannot replace biological replication for a reproducible time effect."),
    ("UMAP、MA、volcano 和 DESeq2 分别是什么？", "UMAP 是表达图谱的降维可视化；MA 图展示平均丰度和表达效应；volcano 把效应与显著性画在一起；DESeq2 才是拟合计数并检验差异的统计方法。没有合适的生物重复，不能用 volcano 的纵轴制造时间显著性。", "UMAP and MA are descriptive displays. A volcano plot needs a defensible significance measure, while DESeq2 is a statistical count model."),
    ("CP10K 和备份 MA 的 CPM 为什么不同？", "主讲先对每个细胞归一化，再取类型内均值，细胞在该均值中权重相同。MA 先汇总同类型原始 counts，再按总 counts 归一化到百万，分子多的细胞权重更大。两者单位和估计对象不同，不能直接代换。", "Mean per-cell CP10K weights cells equally; summed-count CPM weights their captured molecules. They summarize different quantities."),
    ("归一化后零是不是静息状态？", "不是。CP10K 的零表示该细胞没有检测到这个基因的 UMI，可能是真低表达，也可能受稀疏采样影响。它不是减去静息基线后的差值。", "Zero means no detected UMI for that gene in that cell; it is not a resting-state baseline."),
    ("深度匹配为什么还不算重复，中肠范围相同吗？", "它重新抽原有分子，没有新取蚊子。脂肪体共同范围 27,148 个细胞都能进入两种深度；中肠 D2 从原范围 6,876 个细胞变为一千 UMI 合格子集的 1,664 个，D7 为 6,497 个。Lipase1 在十次抽样中仍以类型内下降为主，但小构成项在一千 UMI 时变号，不能说各项数值完全不变，也不能把检查全当成相同细胞的抽分子实验。", "Depth checks do not add biological replication. The midgut qualifying subset changes; the within-type decline persists, while its small mixture term can change sign."),
    ("为什么选 NimB2 和 VLG-1，是最显著的 DEGs 吗？", "它们来自已有的、以来源注释引导的免疫候选筛选，都通过原始数据和五百／一千 UMI 技术检查。这里选择它们，是为了对照相近的总体增量和不同的 C/W 结构；不是最显著 DEG 排名，也不是无偏的新基因发现。NimB2 是免疫细胞标记，VLG-1 是免疫相关基因，都不称类型专属。", "They are illustrative contrasts from the existing annotation-led immune-candidate screen and pass the original and matched-depth technical gates, not top significant DEGs or an unbiased discovery."),
    ("之前的 Cuticle 为什么没有了？", "那是 AAEL015163 基因的简短图示标签，并非细胞名。相关异质性原文已有描述；它属于另一段探索，不直接回答现在这条主线。", "Cuticle referred to the AAEL015163 gene, not a cell type. That separate exploratory question is outside the revised main talk."),
    ("这次有自己的工作吗，下一步如何验证？", "有：将整体变化量化为构成与类型内两项，并比较脂肪体两个例子和中肠 Lipase1。下一步需要多个独立蚊子池、统一解剖与处理，再结合细胞计数、RNA 成像；若讨论消化功能，还需蛋白或酶活性测量。", "The added work compares mixture and within-type terms across the immune-associated and digestive examples. Independent pools and direct cellular or functional measurements would test the interpretation."),
    ("VLG-1 不是抗病毒因子吗？", "不能直接这样概括。埃及伊蚊的原始功能研究将它与应激和病毒相互作用联系起来，并未建立一个简单的抗病毒或 JAK-STAT 激活开关。因此这里只解释相对 RNA，不由表达升高推断抗病毒增强。", "VLG-1 is linked to stress and virus interactions; its increased RNA is not evidence of an established antiviral or JAK-STAT activation switch."),
    ("Lipase1 降低是不是证明消化酶活性降低？", "不是。我们观察到的是脂质分解相关基因的相对 RNA 降低。固定构成后降幅保留，是表达层面的比较结果；酶活性、蛋白水平和功能机制都需要额外实验。", "The result concerns relative Lipase1 RNA. It does not measure enzyme activity, protein abundance or a causal mechanism."),
    ("UMAP 的颜色类变少，是重新注释细胞了吗？", "没有。原始十六种标签保留，只用九组颜色方便读图；Oenocytes 与 Oenocytoids 也分别显示。后续十一类型的比例、均值与拆分仍用原始参考类型，不用颜色组代替。", "The nine UMAP colors are display groups only. All sixteen author labels remain, and the analysis uses the original reference types."),
    ("UMAP 左右是哪天，空间分离能证明分化吗？", "左侧主区域是 D7，右侧主区域是 D2，但有一个 D2 的 Oenocyte 落在左区。每天只有一个混池文库，day 与 library 重合。这里只标注已核对的主区域，不能把分离当成连续轨迹、分化或时间因果，也不把多个空间块命名为新亚型。", "The dominant regions are day seven on the left and day two on the right, with one day-two exception. Day and library are confounded, so separation is not a trajectory or causal time effect."),
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--data", type=Path, default=Path("provenance/story_v3_data.json"))
    parser.add_argument("--evidence", type=Path, default=Path("provenance/evidence_v5_data.json"))
    parser.add_argument("--accounting", type=Path, default=Path("results/evidence_v5/all_11_type_accounting.csv"))
    parser.add_argument("--digestion", type=Path, default=Path("provenance/digestion_v6_data.json"))
    parser.add_argument("--digestion-accounting", type=Path, default=Path("results/evidence_v6/lipase1_six_type_accounting.csv"))
    parser.add_argument("--digestion-draws", type=Path, default=Path("results/evidence_v6/lipase1_exact_depth_draws.csv"))
    parser.add_argument("--atlas", type=Path, default=Path("provenance/atlas_v7_data.json"))
    parser.add_argument("--atlas-mapping", type=Path, default=Path("results/evidence_v7/fatbody_author_label_display_mapping.csv"))
    parser.add_argument("--atlas-points", type=Path, default=Path("results/evidence_v7/fatbody_all_cells_umap.csv.gz"))
    parser.add_argument("--label-audit", type=Path, default=Path("provenance/atlas_v8_label_audit.json"))
    parser.add_argument("--timing", type=Path, default=Path("provenance/presentation_v8_timing_and_script.json"))
    parser.add_argument("--preview-dir", type=Path, default=Path(".build/story_v8"))
    parser.add_argument("--output", type=Path, default=Path("deliverables/PROJECT_GUIDE_ZH_Dec08_v8.html"))
    args = parser.parse_args()
    root = args.root.resolve()

    def resolve(p: Path) -> Path:
        return p if p.is_absolute() else root / p

    inputs = [resolve(args.data), resolve(args.timing), resolve(args.evidence), resolve(args.accounting), resolve(args.digestion), resolve(args.digestion_accounting), resolve(args.digestion_draws), resolve(args.atlas), resolve(args.atlas_mapping), resolve(args.atlas_points), resolve(args.label_audit)]
    inputs += [resolve(args.preview_dir) / f"slide-{i:02d}.png" for i in range(2, 9)]
    missing = [str(p.relative_to(root)) if p.is_relative_to(root) else p.name for p in inputs if not p.exists()]
    if missing:
        parser.exit(2, "Guide not written; finish the v8 slide build first. Missing: " + ", ".join(missing) + "\n")
    data = json.loads(inputs[0].read_text(encoding="utf-8"))
    timing = json.loads(inputs[1].read_text(encoding="utf-8"))
    evidence = json.loads(inputs[2].read_text(encoding="utf-8"))
    assert isinstance(evidence, dict), "The v5 evidence input must be a JSON object."
    with inputs[3].open(encoding="utf-8", newline="") as handle:
        accounting_rows = list(csv.DictReader(handle))
    digestion = json.loads(inputs[4].read_text(encoding="utf-8"))
    with inputs[5].open(encoding="utf-8", newline="") as handle:
        digestion_rows = list(csv.DictReader(handle))
    with inputs[6].open(encoding="utf-8", newline="") as handle:
        digestion_draws = list(csv.DictReader(handle))
    atlas = json.loads(inputs[7].read_text(encoding="utf-8"))
    with inputs[8].open(encoding="utf-8", newline="") as handle:
        atlas_mapping = list(csv.DictReader(handle))
    with gzip.open(inputs[9], mode="rt", encoding="utf-8", newline="") as handle:
        atlas_points = list(csv.DictReader(handle))
    label_audit = json.loads(inputs[10].read_text(encoding="utf-8"))
    validate_atlas(atlas, atlas_mapping, atlas_points, data)
    validate_label_audit(label_audit, atlas_points, atlas)
    validate_digestion(digestion, digestion_rows, digestion_draws)
    validate_evidence(data, evidence, accounting_rows)
    visible = [s for s in timing["slides"] if not s["backup"]]
    backups = [s for s in timing["slides"] if s["backup"]]
    assert len(visible) == timing["visible_slides"] == 11
    assert len(backups) == timing["hidden_backup_slides"] == 4
    assert timing["main_content_slides"] == 9
    seconds = sum(s["seconds"] for s in visible)
    assert seconds == timing["allocated_seconds"] == 342
    assert seconds <= timing["talk_limit_seconds"] == 360
    assert timing["qa_seconds"] == 240
    assert timing["presentation_date"] == "2026-12-08"
    assert data["day2"]["cells"] == 13233 and data["day7"]["cells"] == 13915
    for day in ("day2", "day7"):
        assert abs(100 * data[day]["granulocytes"] / data[day]["cells"] - data[day]["granulocyte_percent"]) < 1e-10
    for g in data["genes"]:
        assert abs(g["mixture"] + g["within"] - g["observed_change"]) < 1e-9
        assert {x["target"] for x in g["depth"]} == {500, 1000}
    assert data["biological_pvalues"] is False

    e = html.escape
    sections = explanatory_sections(data)
    explanation = primer_html(data) + derivation_html(data) + "".join(p for _, _, paras in sections for p in paras)
    chinese_chars = len(re.findall(r"[\u4e00-\u9fff]", explanation))
    assert 1000 <= chinese_chars <= 3400, chinese_chars
    parts = [
        '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width,initial-scale=1">',
        '<title>蚊子免疫 RNA 项目：新版说明与六分钟讲稿</title>',
        "<style>" + CSS + "</style></head><body>",
        "<h1>蚊子免疫 RNA 项目：新版说明与六分钟讲稿</h1>",
        '<p class="small">Haotian Tang · Biology and Omics · 8 December 2026 · v8</p>',
        '<p>主讲题目：<span lang="en">Interpreting immune RNA after a mosquito bloodmeal</span>。这份指南按新版演讲范围讲解；先读中文说明，再用后面的英文逐页练习。</p>',
        '<nav><a href="#primer">结果链条</a><a href="#derivation">3.09与1.78怎么算</a><a href="#method">方法与单位</a><a href="#talk">逐页讲稿</a><a href="#qa">Q&amp;A</a><a href="#files">文件</a></nav>',
        primer_html(data),
        atlas_scope_html(atlas, data),
        orientation_html(label_audit, atlas_points),
        gene_background_html(),
        derivation_html(data),
        type_evidence_html(evidence, accounting_rows),
        digestion_html(digestion),
    ]
    for ident, title, paras in sections:
        parts.append(f'<h2 id="{ident}">{e(title)}</h2>')
        parts.extend("<p>" + e(p) + "</p>" for p in paras)

    parts += [
        '<h3>第2页的完整质控后细胞数</h3>',
        '<div class="table-wrap"><table><thead><tr><th>组织</th><th>D2</th><th>D7</th></tr></thead><tbody><tr><td>中肠</td><td>7,512</td><td>6,935</td></tr><tr><td>脂肪体制备</td><td>13,400</td><td>14,326</td></tr></tbody></table></div>',
        '<p class="small">总计 42,173 个质控后细胞。这是完整图谱的细胞数。脂肪体十一类型分析范围使用 13,233 / 13,915 个细胞；中肠 Lipase1 使用六种共同类型、6,876 / 6,497 个细胞。它们是各自明确限定的范围，不能互换分母。</p>',
        "<h3>需要时再看的公式</h3>",
        '<pre class="formula">总体均值 = Σ pₜ × μₜ\nΔ = C + W\nC = Σ (p₇ − p₂) × (μ₇ + μ₂) / 2\nW = Σ (p₇ + p₂) / 2 × (μ₇ − μ₂)</pre>',
        "<p>p 是各组织共同范围内的参考类型比例，μ 是类型内线性平均每细胞 CP10K。共同权重 p* = (p₂ + p₇) / 2；固定构成后的均值差等于 W。脂肪体求和遍历十一种类型，中肠 Lipase1 遍历六种，不合并组织，也不对单细胞取 log 后再做这个拆分。</p>",
        '<div class="table-wrap"><table><thead><tr><th>基因</th><th>D2 均值</th><th>D7 均值</th><th>总变化</th><th>构成 C</th><th>类型内 W</th></tr></thead><tbody>',
    ]
    for g in data["genes"]:
        values = [g["label"], *[f"{g[k]:.2f}" for k in ("observed_day2", "observed_day7", "observed_change", "mixture", "within")]]
        parts.append("<tr>" + "".join("<td>" + e(str(x)) + "</td>" for x in values) + "</tr>")
    parts += [
        '</tbody></table></div><p class="small">表中单位均为 CP10K。末位差异来自显示舍入；计算使用未舍入值。</p>',
        '<h2 id="talk">六分钟演讲：逐页英文与中文解释</h2>',
        '<p>九页主讲（含封面）加 References、Thank you，共十一页可见；另有四页隐藏 Q&amp;A 备份。计划 5 分 42 秒，留下 18 秒换页余量，随后 4 分钟 Q&amp;A。下列英文和逐页中文解释直接读取最终 v8 timing JSON。</p>',
        '<div class="table-wrap"><table><thead><tr><th>页码</th><th>内容</th><th>计划秒数</th><th>累计</th></tr></thead><tbody>',
    ]
    cumulative = 0
    for s in visible:
        cumulative += s["seconds"]
        parts.append(f'<tr><td>{s["slide"]}</td><td>{e(s["title"])}</td><td>{s["seconds"]}</td><td>{cumulative // 60}:{cumulative % 60:02d}</td></tr>')
    parts.append("</tbody></table></div>")
    for s in visible:
        parts.append(f'<h3>Slide {s["slide"]} · {s["seconds"]} 秒 · {e(s["title"])}</h3>')
        if 2 <= s["slide"] <= 8:
            preview = resolve(args.preview_dir) / f'slide-{s["slide"]:02d}.png'
            png = preview.read_bytes()
            assert png[:8] == b"\x89PNG\r\n\x1a\n"
            encoded = base64.b64encode(png).decode("ascii")
            parts.append(f'<figure><img src="data:image/png;base64,{encoded}" alt="{e(s["title"])}"><figcaption>新版第 {s["slide"]} 页预览，已嵌入本文件，可离线查看。</figcaption></figure>')
        parts += ['<blockquote lang="en">' + e(s["english"]) + "</blockquote>", "<p><strong>中文解释：</strong>" + e(s["chinese"]) + "</p>"]

    parts += ['<h2 id="qa">四分钟 Q&amp;A：先回答一句，再补充理由</h2><dl>']
    for i, (question, chinese, english) in enumerate(QA, 1):
        parts += [f"<dt>{i}. {e(question)}</dt>", "<dd><p>" + e(chinese) + '</p><p lang="en" class="english">' + e(english) + "</p>"]
        if question == "VLG-1 不是抗病毒因子吗？":
            parts.append('<p class="small">来源：<a href="https://doi.org/10.1186/s12915-025-02325-5">Couderc et al. (2025)</a>。</p>')
        parts.append("</dd>")
    parts += ["</dl>", "<h3>四页隐藏备份分别支持什么问题？</h3><ul>"]
    for s in backups:
        parts.append(f'<li>第 {s["slide"]} 页：{e(s["title"])}。{e(s["chinese"])}</li>')
    parts += [
        '</ul><h2 id="files">文件与来源</h2>',
        '<p>以下使用项目内相对路径。HTML 的说明、讲稿与七张预览本身无需联网；点击项目文件时，需保留项目目录结构。</p>',
        '<ul><li><a href="Mosquito_Final_Presentation_Dec08_v8.pptx">新版 PowerPoint</a></li>',
        '<li><a href="Presentation_Notes_6min_Dec08_v8.txt">新版逐页讲稿 TXT</a></li>',
        '<li><a href="../provenance/story_v3_data.json">主讲数字与来源表</a></li>',
        '<li><a href="../provenance/evidence_v5_data.json">新增类型层面及重加权证据</a></li>',
        '<li><a href="../provenance/digestion_v6_data.json">Lipase1 中肠比较与深度检查</a></li>',
        '<li><a href="../provenance/atlas_v7_data.json">完整脂肪体图谱与展示分组说明</a></li>',
        '<li><a href="../provenance/atlas_v8_label_audit.json">类型位置标注与日期方向核查</a></li>',
        '<li><a href="../provenance/presentation_v8_timing_and_script.json">最终逐页时间与讲稿 JSON</a></li>',
        '<li><a href="../README.md">完整项目说明与运行方式</a></li>',
        '<li><a href="../scripts/07_composition_state.py">细胞构成与表达拆分代码</a></li>',
        '<li><a href="../scripts/52_build_labeled_guide.py">本指南生成代码</a></li></ul>',
        '<p>在 final_project 目录中，完成新版幻灯片生成后运行：</p><pre>python scripts/52_build_labeled_guide.py</pre>',
        '<p>原始研究：Vial et al. (2025), <em>Single-cell transcriptional landscapes of Aedes aegypti midgut and fat body after a bloodmeal</em>. <a href="https://doi.org/10.1016/j.xgen.2025.100924">DOI: 10.1016/j.xgen.2025.100924</a>。公开数据：<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673">GSE281673</a>。</p>',
        '<p>VLG-1 功能：Couderc et al. (2025), <em>Aedes aegypti VLG-1 challenges the assumed antiviral nature of Vago genes</em>. <a href="https://doi.org/10.1186/s12915-025-02325-5">DOI: 10.1186/s12915-025-02325-5</a>。</p>',
        '<p class="small">独立生物学重复与单细胞差异分析的方法背景：<a href="https://doi.org/10.1038/s41467-021-25960-2">Squair et al. (2021)</a>。本项目不将细胞级检验解释成独立样本支持的时间效应。</p>',
        "</body></html>",
    ]
    result = "\n".join(parts)
    assert "/Users/" not in result
    assert "<script" not in result and 'src="http' not in result
    assert result.count('src="data:image/png;base64,') == 7
    assert result.count('<blockquote lang="en">') == 11
    assert result.count("<dt>") == len(QA) == 20
    for s in visible:
        assert e(s["english"]) in result and e(s["chinese"]) in result
    output = resolve(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(result, encoding="utf-8")
    english_words = sum(len(re.findall(r"\b[\w'-]+\b", s["english"])) for s in visible)
    print(json.dumps({"output": str(output.relative_to(root)), "bytes": output.stat().st_size,
                      "explanation_chinese_characters": chinese_chars, "visible_slides": len(visible),
                      "hidden_backups": len(backups), "english_words": english_words,
                      "allocated_seconds": seconds, "qa_items": len(QA),
                      "embedded_previews": 7}, ensure_ascii=False))


if __name__ == "__main__":
    main()
