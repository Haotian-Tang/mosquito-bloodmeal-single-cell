"""Build the offline Chinese guide for the simplified six-content-slide v4 presentation.

Uses only the standard library. Run after the v4 presentation builder so
the authoritative timing JSON and main-slide previews are available. This
builder reads analyses and slides; its only output is the requested guide HTML.
"""

from __future__ import annotations

import argparse
import base64
import html
import json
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
            "吸血后，蚊子既要消化血餐、为卵提供营养，也要维持防御。我们的问题是：Day 2 与 Day 7 的免疫相关 RNA 均值为什么不同？可能是样本里捕获到的细胞类型比例变了，也可能是同类细胞里的相对 RNA 表达变了。项目利用单细胞数据把这两部分分开，避免把组织均值的增加直接解释为每个细胞都变得更活跃。",
            "中肠负责血液消化和局部防御；腹部脂肪体参与营养代谢、卵黄蛋白合成和全身防御。新版主讲聚焦脂肪体制备，因为其中同时捕获了代谢细胞和免疫粒细胞。这里的脂肪体样本也包含附着的腹部组织，并非纯化后的脂肪体细胞。",
        ]),
        ("design", "数据从哪里来，实验怎样做？", [
            "原研究给雌性埃及伊蚊人工饲喂兔红细胞配制的血餐，使用膜饲喂器，并非让蚊子叮咬活兔。Day 2 和 Day 7 各取七只雌蚊，每只同时提供配对中肠和脂肪体；同一天的七份中肠、七份脂肪体分别混池，共四个单细胞文库，十四只蚊子。组织解离后采用 10x scRNA-seq，质控后保留 42,173 个细胞。两个时间点不是重复跟踪同一只蚊子，也没有未吸血对照。",
            "七只蚊子混池后只得到一个被测样本，不是七个独立生物学重复。很多细胞能刻画这个池，却不能估计不同蚊子池之间的变异。因此两天的差异也可能包含取样、制备和文库差异，不能据此确立可重复的时间效应。",
        ]),
        ("method", "我们怎样把细胞构成和类型内变化分开？", [
            "先读取公开整数 counts 和作者细胞标签，恢复发表图谱保留的细胞，再计算每个细胞的 CP10K：某基因 UMI 除以该细胞全部宿主基因 UMI，再乘一万。它是相对表达单位；0 表示该细胞中没有检测到该基因，不表示静息状态被设成零。",
            "随后限定两天都至少有一百个细胞的十一种参考类型。在每种类型中，计算线性 CP10K 均值；再以该类型在共同范围内的捕获比例加权，得到整体均值。把两天的平均类型比例作为共同权重，可以问：若细胞构成相同，还剩多少表达差异？",
            "总体均值差可以精确写成构成项 C 加类型内项 W。C 使用比例差和两天类型均值的平均值；W 使用类型内表达差和两天比例的平均值。两项相加正好等于观察到的均值差。这是对数据的对称算术拆分，不是因果解释，也不证明 W 是纯粹的细胞内调控：参考类型内部还可能混有未拆分的状态。",
        ]),
        ("finding", "这次讲哪些结果？", [
            f"第4页先看捕获构成。UMAP 中每点是一细胞，橙色突出粒细胞；位置相近表示 RNA 图谱相似。共同范围内，D2 为 {d2['granulocytes']:,}/{d2['cells']:,}，D7 为 {d7['granulocytes']:,}/{d7['cells']:,}，比例从 {d2['granulocyte_percent']:.2f}% 变为 {d7['granulocyte_percent']:.2f}%。这是捕获比例，不能说体内粒细胞数量翻倍。",
            f"然后比较总体增量相近的两个基因。NimB2 增加 {n['observed_change']:.2f} CP10K，其中 C 为 {n['mixture']:.2f}，W 为 {n['within']:.2f}；VLG-1 增加 {v['observed_change']:.2f}，其中 C 为 {v['mixture']:.2f}，W 为 {v['within']:.2f}。前者对细胞构成更敏感，后者主要保留为同参考类型内的变化。NimB2 不是粒细胞专属，不能把全部 C 都归给粒细胞。",
            "第6页就是这两个基因的答案：捕获构成和同类型相对表达两项都为正，但不同基因的主要来源不同。把每个细胞抽到相同的五百或一千 UMI 后，方向及 C、W 大小关系仍保留。这检查测量深度，没有增加生物学重复。不能断言免疫增强、绝对 mRNA 增加或粒细胞增殖；下一步需要独立蚊子池和直接免疫细胞计数。",
        ]),
        ("scope", "这和复现原文、之前的探索是什么关系？", [
            "恢复数据、沿用参考细胞类型和 UMAP 属于原图谱的复现基础；细胞构成与类型内表达拆分是我们追加的量化问题，中期已做构成探索，新版用两个例子讲清它的生物学含义。更早的粒细胞亚群、关联和外部比较仍是探索背景，不作为这六页内容的结论。",
            "之前的 Cuticle 标签指 AAEL015163 这个角质层相关基因，不是一个名叫 Cuticle 的细胞类型。原文已描述相关粒细胞异质性；新版不讲这段，是因为它偏离当前的构成与类型内表达主问题。新版也不把 MA、UMAP、DESeq2 和 volcano 当作同一种方法：前两者帮助展示数据，DESeq2 是计数统计模型，volcano 是需要有效检验结果的图。",
        ]),
    ]


def primer_html(data: dict) -> str:
    """A direct reading aid before the longer project explanation."""
    d2, d7 = data["day2"], data["day7"]
    genes = {g["label"]: g for g in data["genes"]}
    n, v = genes["NimB2"], genes["VLG-1"]
    return f'''
<h2 id="primer">先弄清背景，再看第4、5、6页</h2>
<div class="table-wrap"><table><thead><tr><th>器官</th><th>在吸血后的主要作用</th></tr></thead><tbody>
<tr><td>中肠 Midgut</td><td>消化血餐、吸收营养，同时提供局部防御。</td></tr>
<tr><td>脂肪体 Fat body</td><td>处理和储存营养、合成卵黄蛋白，并参与全身性防御。</td></tr>
</tbody></table></div>
<p><strong>为什么比较这两个时间点？</strong>D2 接近消化完成，卵黄蛋白合成逐渐减弱；D7 是较晚的组织稳态阶段。原实验没有提供产卵条件，也没有未吸血对照，所以这不是“吸血前后”或“静息为零”的比较。这些生理阶段是作者的取样依据，不能用来证明所有观察差异都由时间造成。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/">Vial et al. 原文与实验方法</a></p>
<p><strong>第4页：先证明捕获到的细胞构成不同。</strong>粒细胞是免疫细胞。在共同的十一种参考类型中，粒细胞捕获比例从 {d2['granulocyte_percent']:.2f}% 变为 {d7['granulocyte_percent']:.2f}%。这只回答“这次测到的样本里，粒细胞占比是否更高”，还没有回答基因在同类型细胞中是否更高表达。分母是共同类型的 {d2['cells']:,} 和 {d7['cells']:,} 个细胞，不是所有脂肪体细胞。</p>
<p><strong>第5页：把基因的整体增加分成两部分。</strong>NimB2 的构成项为 +{n['mixture']:.2f}，同类型相对表达项为 +{n['within']:.2f}；VLG-1 分别为 +{v['mixture']:.2f} 和 +{v['within']:.2f} CP10K。橙色段较长表示更受捕获构成变化影响，青色段较长表示更多差异保留在同参考类型内部。两者都增加，侧重点却不同。</p>
<p><strong>第6页：直接回答研究问题。</strong>答案是两种来源都有，而且因基因而异：NimB2 更受捕获构成影响；VLG-1 的增加主要留在同参考类型内。这里“更多细胞”只指捕获比例更高，“更多 RNA”只指归一化后的相对表达更高。它们不能证明体内细胞数、绝对 RNA 或免疫功能增强。同类型内部还可能包含未拆分状态和文库差异。第6页收束这一答案，随后进入文献和致谢，不再重复一页结论。</p>
'''


QA = [
    ("为什么不直接说免疫增强？", "我们测量的是免疫相关基因的相对 RNA 和捕获构成，没有免疫功能实验。不同基因还可能承担多种功能。", "We measured relative RNA and captured proportions, not immune function."),
    ("这里的 more cells 和 more mRNA 各是什么意思？", "more cells 指共同范围内某类型被捕获的比例更高；more mRNA 指每细胞归一化后的相对表达更高。两者都不是体内绝对数量。", "They mean a higher captured fraction and higher relative RNA within a type, not absolute cell or RNA counts."),
    ("为什么是十一种类型，比例为什么不是全图谱的比例？", "拆分只保留两天都至少有一百个细胞的类型，避免稀少类型的均值不稳定；因此分母是 13,233 和 13,915，而不是全部脂肪体细胞数。", "The accounting uses eleven adequately represented reference types, so the denominators are restricted to that shared compartment."),
    ("固定细胞构成究竟固定了什么？", "固定的是每种参考类型的权重，取 D2 与 D7 比例的平均值。细胞的表达数据并没有被改成相同。", "I use the average of the two days' type proportions as common weights, while retaining each day's measured expression."),
    ("C 和 W 是模型拟合出来的吗？", "不是。它们在线性 CP10K 均值尺度上构成一个精确恒等式：构成项加类型内项等于总体均值差；不能解读为因果贡献。", "They are terms in an exact accounting identity, not estimated causal contributions."),
    ("W 能证明同一个细胞变了吗？", "不能。两天采样不同蚊子；W 是同参考类型之间的均值差，还可能包括类型内部状态构成以及文库差异。", "Within-type change can still include unresolved substates and library differences; individual cells were not followed over time."),
    ("为什么不做 t test、DESeq2 或 memento？", "问题在于每个组织每天只有一个独立混池文库。把细胞当成独立蚊子池会形成伪重复；这些工具不能凭空补足样本间变异。这里不做群体时间效应的显著性结论。", "There is only one independent pooled library per tissue and day. A cell-level test cannot replace biological replication for a reproducible time effect."),
    ("UMAP、MA、volcano 和 DESeq2 分别是什么？", "UMAP 是表达图谱的降维可视化；MA 图展示平均丰度和表达效应；volcano 把效应与显著性画在一起；DESeq2 才是拟合计数并检验差异的统计方法。没有合适的生物重复，不能用 volcano 的纵轴制造时间显著性。", "UMAP and MA are descriptive displays. A volcano plot needs a defensible significance measure, while DESeq2 is a statistical count model."),
    ("CP10K 和备份 MA 的 CPM 为什么不同？", "主讲先对每个细胞归一化，再取类型内均值，细胞在该均值中权重相同。MA 先汇总同类型原始 counts，再按总 counts 归一化到百万，分子多的细胞权重更大。两者单位和估计对象不同，不能直接代换。", "Mean per-cell CP10K weights cells equally; summed-count CPM weights their captured molecules. They summarize different quantities."),
    ("归一化后零是不是静息状态？", "不是。CP10K 的零表示该细胞没有检测到这个基因的 UMI，可能是真低表达，也可能受稀疏采样影响。它不是减去静息基线后的差值。", "Zero means no detected UMI for that gene in that cell; it is not a resting-state baseline."),
    ("深度匹配为什么还不算重复？", "它从同一批细胞已捕获的分子中重新抽样，每个目标深度做五次。它检查分子深度的影响，没有重新取蚊子、解剖或独立建库。", "Molecule resampling checks depth sensitivity; it does not create new mosquito pools or new libraries."),
    ("为什么选 NimB2 和 VLG-1，是最显著的 DEGs 吗？", "它们来自已有的、以来源注释引导的免疫候选筛选，都通过原始数据和五百／一千 UMI 技术检查。这里选择它们，是为了对照相近的总体增量和不同的 C/W 结构；不是最显著 DEG 排名，也不是无偏的新基因发现。NimB2 是免疫细胞标记，VLG-1 是免疫相关基因，都不称类型专属。", "They are illustrative contrasts from the existing annotation-led immune-candidate screen and pass the original and matched-depth technical gates, not top significant DEGs or an unbiased discovery."),
    ("之前的 Cuticle 为什么没有了？", "那是 AAEL015163 基因的简短图示标签，并非细胞名。相关异质性原文已有描述；它属于另一段探索，不直接回答现在这条主线。", "Cuticle referred to the AAEL015163 gene, not a cell type. That separate exploratory question is outside the revised main talk."),
    ("这次有自己的工作吗，下一步如何验证？", "有：把构成和类型内变化量化，并用两基因及分子深度匹配检验解释是否一致。下一步在每个时间点采集多个独立蚊子池，统一解剖和处理，并结合免疫细胞直接计数与 RNA 成像。", "The added work quantifies mixture and within-type terms. Independent pools, direct immune-cell counts and RNA imaging would test biological reproducibility."),
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--data", type=Path, default=Path("provenance/story_v3_data.json"))
    parser.add_argument("--timing", type=Path, default=Path("provenance/presentation_v4_timing_and_script.json"))
    parser.add_argument("--preview-dir", type=Path, default=Path(".build/story_v4"))
    parser.add_argument("--output", type=Path, default=Path("deliverables/PROJECT_GUIDE_ZH_Dec08_v4.html"))
    args = parser.parse_args()
    root = args.root.resolve()

    def resolve(p: Path) -> Path:
        return p if p.is_absolute() else root / p

    inputs = [resolve(args.data), resolve(args.timing)]
    inputs += [resolve(args.preview_dir) / f"slide-{i:02d}.png" for i in range(2, 6)]
    missing = [str(p.relative_to(root)) if p.is_relative_to(root) else p.name for p in inputs if not p.exists()]
    if missing:
        parser.exit(2, "Guide not written; finish the v4 slide build first. Missing: " + ", ".join(missing) + "\n")
    data = json.loads(inputs[0].read_text(encoding="utf-8"))
    timing = json.loads(inputs[1].read_text(encoding="utf-8"))
    visible = [s for s in timing["slides"] if not s["backup"]]
    backups = [s for s in timing["slides"] if s["backup"]]
    assert len(visible) == timing["visible_slides"] == 8
    assert len(backups) == timing["hidden_backup_slides"] == 4
    assert timing["main_content_slides"] == 6
    seconds = sum(s["seconds"] for s in visible)
    assert seconds == timing["allocated_seconds"] == 352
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
    explanation = primer_html(data) + "".join(p for _, _, paras in sections for p in paras)
    chinese_chars = len(re.findall(r"[\u4e00-\u9fff]", explanation))
    assert 1000 <= chinese_chars <= 1800, chinese_chars
    parts = [
        '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width,initial-scale=1">',
        '<title>蚊子免疫 RNA 项目：新版说明与六分钟讲稿</title>',
        "<style>" + CSS + "</style></head><body>",
        "<h1>蚊子免疫 RNA 项目：新版说明与六分钟讲稿</h1>",
        '<p class="small">Haotian Tang · Biology and Omics · 8 December 2026 · v4</p>',
        '<p>主讲题目：<span lang="en">Interpreting immune RNA after a mosquito bloodmeal</span>。这份指南按新版演讲范围讲解；先读中文说明，再用后面的英文逐页练习。</p>',
        '<nav><a href="#primer">先看懂三页结果</a><a href="#question">项目问题</a><a href="#method">方法与单位</a><a href="#talk">逐页讲稿</a><a href="#qa">Q&amp;A</a><a href="#files">文件</a></nav>',
        primer_html(data),
    ]
    for ident, title, paras in sections:
        parts.append(f'<h2 id="{ident}">{e(title)}</h2>')
        parts.extend("<p>" + e(p) + "</p>" for p in paras)

    parts += [
        '<h3>第2页的完整质控后细胞数</h3>',
        '<div class="table-wrap"><table><thead><tr><th>组织</th><th>D2</th><th>D7</th></tr></thead><tbody><tr><td>中肠</td><td>7,512</td><td>6,935</td></tr><tr><td>脂肪体制备</td><td>13,400</td><td>14,326</td></tr></tbody></table></div>',
        '<p class="small">总计 42,173 个质控后细胞。这是完整图谱的细胞数；第4至6页的十一类型分析范围使用另一组明确标出的分母。</p>',
        "<h3>需要时再看的公式</h3>",
        '<pre class="formula">总体均值 = Σ pₜ × μₜ\nΔ = C + W\nC = Σ (p₇ − p₂) × (μ₇ + μ₂) / 2\nW = Σ (p₇ + p₂) / 2 × (μ₇ − μ₂)</pre>',
        "<p>p 是共同范围内某参考类型的捕获比例，μ 是该类型的线性平均每细胞 CP10K。共同权重 p* = (p₂ + p₇) / 2；固定构成后的均值差恰好等于 W。求和遍历十一种类型，不对单细胞取 log 后再做这个拆分。</p>",
        '<div class="table-wrap"><table><thead><tr><th>基因</th><th>D2 均值</th><th>D7 均值</th><th>总变化</th><th>构成 C</th><th>类型内 W</th></tr></thead><tbody>',
    ]
    for g in data["genes"]:
        values = [g["label"], *[f"{g[k]:.2f}" for k in ("observed_day2", "observed_day7", "observed_change", "mixture", "within")]]
        parts.append("<tr>" + "".join("<td>" + e(str(x)) + "</td>" for x in values) + "</tr>")
    parts += [
        '</tbody></table></div><p class="small">表中单位均为 CP10K。末位差异来自显示舍入；计算使用未舍入值。</p>',
        '<h2 id="talk">六分钟演讲：逐页英文与中文解释</h2>',
        '<p>六页内容加 References、Thank you，共八页可见；另有四页隐藏 Q&amp;A 备份。计划 5 分 52 秒，留下 8 秒换页余量，随后 4 分钟 Q&amp;A。下列英文和逐页中文解释直接读取最终 v4 timing JSON。</p>',
        '<div class="table-wrap"><table><thead><tr><th>页码</th><th>内容</th><th>计划秒数</th><th>累计</th></tr></thead><tbody>',
    ]
    cumulative = 0
    for s in visible:
        cumulative += s["seconds"]
        parts.append(f'<tr><td>{s["slide"]}</td><td>{e(s["title"])}</td><td>{s["seconds"]}</td><td>{cumulative // 60}:{cumulative % 60:02d}</td></tr>')
    parts.append("</tbody></table></div>")
    for s in visible:
        parts.append(f'<h3>Slide {s["slide"]} · {s["seconds"]} 秒 · {e(s["title"])}</h3>')
        if 2 <= s["slide"] <= 5:
            preview = resolve(args.preview_dir) / f'slide-{s["slide"]:02d}.png'
            png = preview.read_bytes()
            assert png[:8] == b"\x89PNG\r\n\x1a\n"
            encoded = base64.b64encode(png).decode("ascii")
            parts.append(f'<figure><img src="data:image/png;base64,{encoded}" alt="{e(s["title"])}"><figcaption>新版第 {s["slide"]} 页预览，已嵌入本文件，可离线查看。</figcaption></figure>')
        parts += ['<blockquote lang="en">' + e(s["english"]) + "</blockquote>", "<p><strong>中文解释：</strong>" + e(s["chinese"]) + "</p>"]

    parts += ['<h2 id="qa">四分钟 Q&amp;A：先回答一句，再补充理由</h2><dl>']
    for i, (question, chinese, english) in enumerate(QA, 1):
        parts += [f"<dt>{i}. {e(question)}</dt>", "<dd><p>" + e(chinese) + '</p><p lang="en" class="english">' + e(english) + "</p></dd>"]
    parts += ["</dl>", "<h3>四页隐藏备份分别支持什么问题？</h3><ul>"]
    for s in backups:
        parts.append(f'<li>第 {s["slide"]} 页：{e(s["title"])}。{e(s["chinese"])}</li>')
    parts += [
        '</ul><h2 id="files">文件与来源</h2>',
        '<p>以下使用项目内相对路径。HTML 的说明、讲稿与四张预览本身无需联网；点击项目文件时，需保留项目目录结构。</p>',
        '<ul><li><a href="Mosquito_Final_Presentation_Dec08_v4.pptx">新版 PowerPoint</a></li>',
        '<li><a href="Presentation_Notes_6min_Dec08_v4.txt">新版逐页讲稿 TXT</a></li>',
        '<li><a href="../provenance/story_v3_data.json">主讲数字与来源表</a></li>',
        '<li><a href="../provenance/presentation_v4_timing_and_script.json">最终逐页时间与讲稿 JSON</a></li>',
        '<li><a href="../README.md">完整项目说明与运行方式</a></li>',
        '<li><a href="../scripts/07_composition_state.py">细胞构成与表达拆分代码</a></li>',
        '<li><a href="../scripts/40_build_simplified_guide.py">本指南生成代码</a></li></ul>',
        '<p>在 final_project 目录中，完成新版幻灯片生成后运行：</p><pre>python scripts/40_build_simplified_guide.py</pre>',
        '<p>原始研究：Vial et al. (2025), <em>Single-cell transcriptional landscapes of Aedes aegypti midgut and fat body after a bloodmeal</em>. <a href="https://doi.org/10.1016/j.xgen.2025.100924">DOI: 10.1016/j.xgen.2025.100924</a>。公开数据：<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673">GSE281673</a>。</p>',
        '<p class="small">独立生物学重复与单细胞差异分析的方法背景：<a href="https://doi.org/10.1038/s41467-021-25960-2">Squair et al. (2021)</a>。本项目不将细胞级检验解释成独立样本支持的时间效应。</p>',
        "</body></html>",
    ]
    result = "\n".join(parts)
    assert "/Users/" not in result
    assert "<script" not in result and 'src="http' not in result
    assert result.count('src="data:image/png;base64,') == 4
    assert result.count('<blockquote lang="en">') == 8
    assert result.count("<dt>") == len(QA) == 14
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
                      "embedded_previews": 4}, ensure_ascii=False))


if __name__ == "__main__":
    main()
