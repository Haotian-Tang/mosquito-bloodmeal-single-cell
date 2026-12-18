"""Build a self-contained Chinese explanation and presentation guide.

Reads the frozen final summaries. It does not change analyses, report or slides.
Run from the project root: python scripts/32_build_guide.py
"""
from pathlib import Path
import argparse
import base64
import html
import json
import re
import zipfile
import xml.etree.ElementTree as ET


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    args=parser.parse_args();root=args.root.resolve()
    prov=root/'provenance';out=root/'deliverables/PROJECT_GUIDE_ZH.html'
    report=json.loads((prov/'final_report_content.json').read_text())
    immune=json.loads((prov/'immune_candidate_summary.json').read_text())
    external=json.loads((prov/'external_comparison_summary.json').read_text())
    talk=json.loads((prov/'presentation_timing_and_script.json').read_text())
    assert talk['main_slides']==9 and talk['backup_slides']==7
    assert sum(s['seconds'] for s in talk['slides'])==talk['allocated_seconds']==340
    assert immune['source_immune_members']==603 and immune['passes_exploratory_screen']==9
    assert immune['all_gene_robust_reversals_retained']==0
    assert immune['LRIM16_passes_screen'] is False
    assert immune['granulocyte_matched_subset_unchanged'] is True
    assert external['matched_timecourse_genes']==4
    pptx=root/'deliverables/Mosquito_Final_Presentation.pptx'
    with zipfile.ZipFile(pptx) as z:
        members=[n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+\.xml',n)]
        assert len(members)==16
        hidden=sum(ET.fromstring(z.read(n)).get('show')=='0' for n in members)
        assert hidden==7
    e=html.escape
    parts=['''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>蚊子血餐单细胞项目说明与演讲指南</title>
<style>
body{max-width:920px;margin:40px auto;padding:0 26px;font-family:system-ui,-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;font-size:17px;line-height:1.8;color:#202020;background:#fff}
h1{font-size:29px;line-height:1.45;margin:0 0 12px}h2{font-size:23px;line-height:1.5;margin:40px 0 12px}h3{font-size:19px;margin:26px 0 7px}p{margin:10px 0}a{color:#174c76;text-decoration:underline}table{border-collapse:collapse;width:100%;margin:15px 0;font-size:15px}th,td{border:1px solid #ccc;padding:9px 12px;text-align:left;vertical-align:top}th{background:#f1f1f1;font-weight:600}code,pre{font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:14px}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f5f5f5;padding:14px 16px;line-height:1.65}figure{margin:22px 0}img{display:block;max-width:100%;height:auto}figcaption{font-size:14px;color:#505050;margin-top:6px}blockquote{margin:12px 0;padding-left:18px;border-left:2px solid #ccc;font-family:Georgia,"Times New Roman",serif;font-size:18px;line-height:1.65}.small{font-size:14px;color:#555}.english{font-family:Georgia,"Times New Roman",serif}li{margin:5px 0}.formula{text-align:center;font-family:Georgia,"Times New Roman",serif;font-size:19px;margin:18px 0}dt{font-weight:650;margin-top:22px}dd{margin:8px 0 18px}nav{font-size:15px;margin:18px 0}nav a{margin-right:18px}@media print{body{max-width:none;margin:0;padding:0;font-size:11pt;line-height:1.55}h1{font-size:18pt}h2{font-size:15pt;margin-top:22px}h3{font-size:12pt}nav{display:none}h2,h3{break-after:avoid}figure,blockquote,tr{break-inside:avoid}a{color:inherit}pre{font-size:9pt}blockquote{font-size:11pt}}
</style></head><body>''']
    parts += ['<h1>蚊子血餐单细胞项目说明与演讲指南</h1>',
              '<p class="small">Haotian Tang · Biology and Omics final project · 2026 年 11 月 29 日</p>',
              '<p>这个项目研究雌性埃及伊蚊吸血后第 2 天与第 7 天的中肠和腹部脂肪体表达差异。我们用公开单细胞数据，先复核图谱，再问：一个组织的平均表达变化，有多少与捕获到的细胞比例有关，有多少发生在相同细胞类型内部？</p>',
              '<nav><a href="#overview">项目做了什么</a><a href="#methods">数据与方法</a><a href="#findings">结果怎么讲</a><a href="#talk">六分钟讲稿</a><a href="#qa">答辩问答</a><a href="#files">文件与运行</a></nav>',
              '<h2 id="overview">整个项目做了什么</h2>',
              '<p>最终交付包括可复现分析代码、整数表达矩阵与来源记录、结果表和科学图、执行过的 notebook、英文报告及英文 slides。以下把三个阶段分开说明，避免把原论文已经报道的模式当成新的发现。</p>',
              '<table><thead><tr><th>阶段</th><th>完成内容</th><th>可以怎样表述</th></tr></thead><tbody>',
              '<tr><td>原图谱再分析</td><td>恢复作者最终选择的 42,173 个细胞，核对 UMI 与检测基因总数，重算标准化、PCA、UMAP、Leiden，并复核消化与免疫基因模式。</td><td>复现与二次分析。细胞身份和主要表达模式已有原论文支持。</td></tr>',
              '<tr><td>Midterm 前后的组成扩展</td><td>固定两个时间点的细胞类型比例，把线性平均表达差异分解成组成项和同类型表达项，并做深度与纳入范围敏感性检查。</td><td>本课程项目增加的分析应用。没有发明新的统计方法，也没有证明因果机制。</td></tr>',
              '<tr><td>Final 新增工作</td><td>以明确规则筛选免疫集合候选，检查粒细胞内部的表达和检测率，查看候选在其他类型中的表达，并加入独立 bulk-gut 数据比较。</td><td>新增可审计的候选筛选与解释。保留筛选失败、方向不一致和缺失基因。</td></tr>',
              '</tbody></table>',
              '<p>一句话概括：我们把“基因在组织平均值上变了”拆成更具体的问题，并检验这些解释对测序深度、细胞范围和外部数据的依赖。</p>',
              '<h2 id="methods">数据和实验设计</h2>',
              '<p>原研究使用来源于加纳 Kumasi 的实验室埃及伊蚊蚊群。5–7 日龄雌蚊接受人工兔红细胞血餐，在吸血后第 2 天和第 7 天取样。每一天取 7 只雌蚊，每只同时提供中肠和腹部脂肪体。中肠各自混成一份，脂肪体各自混成另一份。因此是两天共 14 只蚊子、4 个单细胞文库，而不是 28 只蚊子。</p>',
              '<table><thead><tr><th>组织</th><th>Day 2 细胞数</th><th>Day 7 细胞数</th><th>独立混样文库</th></tr></thead><tbody><tr><td>中肠</td><td>7,512</td><td>6,935</td><td>每个时间点 1 个</td></tr><tr><td>腹部脂肪体及附着组织</td><td>13,400</td><td>14,326</td><td>每个时间点 1 个</td></tr><tr><td>合计</td><td>20,912</td><td>21,261</td><td>4 个</td></tr></tbody></table>',
              '<p>第 2 天对应较晚的消化和逐渐减弱的卵黄生成阶段；第 7 天是作者解释的较晚稳态阶段。实验没有未吸血对照，而且蚊子不能产卵。因此不能把第 7 天说成普通的“未刺激”或产卵后基线。脂肪体样本包含附着腹部组织，出现血细胞、肌肉等细胞并不奇怪。</p>',
              '<p>我们从公开整数 count 矩阵开始，没有下载 FASTQ 后重新比对。作者最终 barcode 白名单和 13 类中肠、16 类脂肪体标签作为参考。所用 19,763 个宿主基因不包含逐细胞病毒计数。</p>',
              '<h3>为什么有几万个细胞，仍然缺少生物学重复</h3>',
              '<p>每个组织、每个时间点只有一次独立混样和建库。同一个文库内的细胞共享取样、解离、捕获和测序过程。增加细胞数能更精确地描述这一次样本，却不能告诉我们换一批蚊子重新做实验后差异是否仍然出现。时间点与文库完全重合，所以细胞级 p 值不能作为可推广时间效应的证据。</p>',
              '<h3>分析流程</h3>',
              '<ol><li>恢复最终图谱细胞，核对整数 counts、UMI 总数和检测基因总数。</li><li>每细胞归一化至 CP10K，log1p 后探索 PCA、UMAP 和 Leiden；作者标签仍是主要参考。</li><li>在相同细胞类型内比较均值、检测比例与带伪计数的 log2 比值。</li><li>在共同细胞类型中固定组成，分解组成与同类型表达变化。</li><li>将每个合格细胞内的分子精确抽样到 500 或 1,000 UMI，每个目标深度运行 5 个随机种子。</li><li>筛选候选并检查粒细胞内模式、其他类型表达，以及独立 bulk-gut 数据。</li></ol>',
              '<h3>CP10K 与图中的零</h3>',
              '<p class="formula">CP10K = 该基因 UMI ÷ 该细胞全部宿主 UMI × 10,000</p>',
              '<p>这是按每个细胞捕获的 RNA 总量进行缩放，没有把静息状态设成 0。零表示没有检测到该基因的 UMI，不能保证生物学上完全不表达。图中的均值接近零，也可能来自只有少数细胞检测到该基因。降维所用 log1p 与结果图中的线性 CP10K 均值需要分清。</p>',
              '<h2 id="findings">结果应该怎样理解</h2>',
              '<h3>已知消化与抗菌模式的复核</h3>',
              '<p>在作者定义的 EC-like 1 中，Lipase 1 平均表达从 12.09 降至约 0.014 CP10K，CHYM 从 84.35 降至 0.21，GAM1 从 0.83 升至 3.11。GAM1 编码抗菌肽 gambicin，属于蚊子的先天免疫相关分子。RNA 升高不能直接证明抗菌功能增强或发生了感染。三个基因也不能代表所有消化和免疫程序。</p>',
              '<h3>固定细胞比例后的 LRIM16</h3>',
              '<p>AAEL008658 又称 LRIM16。脂肪体共同细胞范围内，观察到的加 1 伪计数 log2 对比为 0.68，固定细胞类型比例后为 0.16。这里把两天的比例都设为它们的平均比例，重新计算表达均值；并没有在实验中改变细胞。</p>',
              '<p>捕获粒细胞比例从 8.5% 升至 18.4%，是这个基因最大的正组成贡献来源。含义是样本里高表达该基因的细胞变多，能解释部分组织平均值变化。不能据此证明整个器官的粒细胞真实扩增，也不能把组成项当成因果中介效应。线性 CP10K 差异可以精确拆分，图上的两个 log2 数字并不可以直接相加。</p>',
              '<h3>Final 的免疫候选筛选</h3>',
              f'<p>从 {immune["source_immune_members"]} 个来源免疫集合成员出发，{immune["original_expression_detection_eligible"]} 个满足原始表达与检测要求，{immune["original_eligible_and_effect_gate"]} 个满足效应门槛，其中 {immune["original_effect_eligible_with_informative_annotation"]} 个有信息性注释，最终 {immune["passes_exploratory_screen"]} 个通过所设的表达、检测、注释与技术方向规则。每一个未通过的基因也保留在完整表中。这些是探索性候选，不是 9 个 FDR 显著 DEGs。规则是在已有结果之后制定的，不能说成预注册。</p>',
              '<p>在捕获的粒细胞内部，C-type lysozyme（LYSC4，AAEL017132）从 1.65 降至 0.52 CP10K，VLG-1（AAEL000200）从 1.63 升至 4.13，LRIM16 从 8.25 小幅升至 9.58。三个基因的方向在两个目标深度、所有技术抽样中都保留。所有 3,683 个粒细胞都满足 1,000 UMI 条件，所以这里的深度检查没有更换细胞子集。这些基因也在其他类型中表达，不能叫粒细胞特异 marker。VLG-1 的产品注释仍不明确，不能单凭名字推断抗病毒功能。</p>',
              '<p>LRIM16 在整个共同脂肪体混合样本的 500 UMI 抽样中，未通过预先继承的 10% 检测率门槛，因此不在最终 9 个通过候选里。它在粒细胞内的原始检测率约为 78% 和 80%，两句话不矛盾：分母一个是所有共同类型细胞，一个只包括粒细胞。</p>',
              '<h3>独立数据提供了什么</h3>',
              '<p>Hixson 等的独立数据是整肠及解剖区域的 bulk RNA-seq，包含糖喂及鸡血后 4–6、24、48 小时的已发表 TPM 汇总。24 到 48 小时，Lipase 1 和 CHYM 降低，GAM1 升高；LRIM16 在整肠中反而降低。这个不一致被保留，没有删掉。四个目标 AAEL ID 精确匹配；AAEL023187 不在所选功能表里，不等于该基因不表达。</p>',
              '<p>它能说明所选基因在另一套实验里的早期时间和解剖背景，但不能验证 Day 2 到 Day 7 的脂肪体发现。终点 48 小时正好是 Day 2，没有 Day 7，也没有纯化粒细胞。TPM 和平均每细胞 CP10K 的绝对值不能直接比较。</p>',
              '<h3>保留的阴性结果与主要限制</h3>',
              '<p>没有基因通过严格的稳健方向反转筛选。技术检查能显示结果对分子深度和细胞范围的敏感性，不能制造生物学重复。作者还在第 7 天更多细胞中检测到内源 PCLV 病毒；本项目没有逐细胞病毒计数，无法把这种影响与时间分开。整个研究应表述为公开数据再分析和可检验假设，而不是新免疫机制或真实细胞扩增的证明。</p>',
              '<h2 id="talk">六分钟 presentation 讲稿</h2>',
              '<p>正式演示为 9 页，后面有 7 页隐藏备份。计划讲稿用时 5 分 40 秒，留 20 秒缓冲，随后 4 分钟 Q&amp;A。下面英文可以作为练习稿；实际演示时围绕图讲，不必逐字朗读。备份页只在相关问题出现时打开。</p>',
              '<table><thead><tr><th>Slide</th><th>计划秒数</th><th>累计</th></tr></thead><tbody>']
    running=0
    for s in talk['slides']:
        running+=s['seconds']
        parts.append(f'<tr><td>{s["slide"]}</td><td>{s["seconds"]}</td><td>{running//60}:{running%60:02d}</td></tr>')
    parts.append('</tbody></table>')
    for s in talk['slides']:
        parts += [f'<h3>Slide {s["slide"]}　{s["seconds"]} 秒</h3>',
                  '<blockquote lang="en">'+e(s['english'])+'</blockquote>',
                  '<p>'+e(s['chinese'])+'</p>']

    qa=[
      ('这个项目到底有什么自己的贡献？',
       '原图谱恢复和几个消化／免疫基因模式属于复现。自己的扩展是固定细胞组成、拆解表达变化，再加入明确的免疫候选筛选、粒细胞内部技术检查和独立数据背景。不是新的统计方法或首次基因发现。',
       'The contribution is an additional composition analysis and auditable candidate follow-up, rather than a new statistical method or a first gene discovery.'),
      ('到底用了 14 只还是 28 只蚊子？',
       '每一天同一批 7 只蚊子同时提供中肠和脂肪体。两个时间点共 14 只，组织分别混成四个文库；不是每种组织再另取 7 只。',
       'Seven females supplied paired tissues at each day, giving fourteen mosquitoes and four pooled libraries.'),
      ('为什么几千个细胞不能直接做显著性检验？',
       '细胞来自同一个混合文库，共享处理过程。细胞级检验能描述这两个已测文库，但其 p 值不能证明换一批蚊子后仍有同样的时间效应。我们没有独立 pool 来估计样本间变异。',
       'Cells are subsamples of one pooled library per condition, so cell-level p-values do not establish a reproducible biological time effect.'),
      ('为什么没有使用 DESeq2 或 memento？',
       'DESeq2 的时间差异检验需要独立样本来估计离散度。memento 能估计单细胞群体的均值、变异和相关性，但不能解除本设计中时间与文库完全重合的问题。换工具不能补出重复；有合适独立重复的数据后才考虑相应模型。',
       'Neither DESeq2 nor memento can recover biological replication or identify a time effect that is fully confounded with library.'),
      ('Normalized 是否意味着静息状态是零？',
       '没有。CP10K 是每个基因的 UMI 除以该细胞总宿主 UMI，再乘 10,000。零只表示未检测到分子，不能等同于静息或绝对不表达。本研究也没有未吸血基线。',
       'CP10K rescales counts by a cell total. Zero means no detected UMI, not a resting-state baseline.'),
      ('GAM1 是什么，升高能说明免疫增强吗？',
       'GAM1 编码抗菌肽 gambicin，是免疫相关效应分子。RNA 升高说明表达模式变化，不能直接证明蛋白量、抗菌功能或感染状态。',
       'GAM1 encodes the antimicrobial peptide gambicin, but its RNA increase alone does not demonstrate stronger immune function.'),
      ('0.68 到 0.16 是什么，是否代表干预有效？',
       '这是同一基因在实际混合比例和固定混合比例下的加 1 伪计数 log2 对比。我们只在计算时重新加权，说明组成会影响平均表达解释，没有做细胞干预，也不构成因果证明。',
       'Fixing the mixture is a computational reweighting. The smaller contrast indicates composition dependence, not an intervention effect.'),
      ('LRIM16 的检测率到底低不低？为什么一处失败、一处又保留？',
       '全体共同脂肪体类型中的稀释，与只看粒细胞是不同分母。LRIM16 在共同混合样本的 500 UMI 抽样中未通过 10% 检测门槛，所以不属于 9 个通过候选；它在粒细胞内约 78%–80% 原始细胞可检测，仍可作为带明确失败说明的例子。',
       'The failed gate concerns the common tissue mixture, while the high detection fraction concerns granulocytes only.'),
      ('9 个候选是不是 9 个显著 DEGs？',
       '不是。它们通过的是明确的效应、检测、注释及技术方向规则，没有时间效应 p 值或 FDR 控制。筛选是事后探索，仍然需要独立样本验证。',
       'These are technically prioritized exploratory candidates, not nine FDR-significant temporal DEGs.'),
      ('这些基因是否证明新的粒细胞状态或是粒细胞特异 marker？',
       '没有。作者标签用于参考分类，我们检查了同类细胞的表达以及其他类型中的检测情况。这些基因并不只在粒细胞中表达，也没有独立确认新的状态或完成 ambient-RNA 校正。',
       'The panel is not granulocyte-specific, and this analysis does not establish new cell states or diagnose ambient RNA.'),
      ('独立数据没有 Day 7，为什么还用？LRIM16 方向相反怎么办？',
       '独立数据用于早期时间和解剖背景。它在 48 小时结束，而且是另一种血餐和 bulk 整肠实验。LRIM16 在其中下降，作为不一致结果保留；不能用它支持脂肪体的 Day 2–Day 7 结论。',
       'The bulk study provides earlier gut context only. Its opposite LRIM16 direction is retained and does not validate the fat-body result.'),
      ('为什么没有做 pseudotime 或完整时间轨迹？',
       '两天测到的是不同细胞、不同蚊子，只有两个横截面。连线只连接条件均值，不能推断同一细胞如何变化或中间何时达到峰值。',
       'Two cross-sectional timepoints cannot establish a continuous trajectory or follow the same cells over time.'),
      ('PCLV 为什么是限制？这是不是 dengue 感染实验？',
       '不是控制的 dengue 挑战。原论文发现第 7 天更多细胞检测到蚊子内源 PCLV；病毒相关差异也可能影响宿主免疫表达。我们的宿主矩阵没有逐细胞病毒负荷，不能分离这个因素。',
       'This is not a controlled dengue challenge. Endogenous PCLV differs by time and remains an unresolved contributor to host expression.'),
      ('怎样让结论更强？下一步最需要什么？',
       '每个时间点增加独立取样、独立建库的混合 pool，并平衡处理批次；同时分别测表达和细胞数量，增加中间时间点。公开数据比较可以提供支持，但不能代替原设计缺少的独立样本。',
       'Independent pools at each timepoint, balanced processing and separate validation of expression and cell abundance are needed.')
    ]
    assert len(qa)==14
    parts += ['<h2 id="qa">四分钟 Q&amp;A 备答</h2>','<p>每次回答先说结论，再解释一个关键原因。通常 20–35 秒回答一个问题即可，公式和门槛可从隐藏备份页调出。</p>','<dl>']
    for i,(q,zh,en) in enumerate(qa,1):
        parts += [f'<dt>{i}. {e(q)}</dt>','<dd><p>'+e(zh)+'</p><p class="english" lang="en">'+e(en)+'</p></dd>']
    parts += ['</dl>','<h2 id="files">文件与运行方式</h2>',
              '<p>所有路径均相对于解压后的 final project 根目录。这个指南位于 <code>deliverables/</code> 中，下列链接使用相对路径。</p>',
              '<ul><li><a href="Mosquito_Final_Report.docx">英文 Word 报告</a>：可编辑正文、表格与公式。</li><li><a href="Mosquito_Final_Report.html">英文 HTML 报告</a>：可在浏览器阅读正文和补充图。</li><li><a href="Mosquito_Final_Presentation.pptx">Final PowerPoint</a>：9 页主讲与 7 页隐藏备份。</li><li><a href="../Final_Project_Walkthrough.ipynb">Final_Project_Walkthrough.ipynb</a>：执行过的结果讲解 notebook。</li><li><a href="../README.md">README.md</a> 与 <a href="../METHODS.md">METHODS.md</a>：安装、数据来源与详细分析规则。</li></ul>',
              '<p>完整包包含处理后的整数矩阵，可以离线检查和重跑下游分析。较小的 source 包没有这些矩阵，需要先恢复公开输入。两种包都不包含原始 FASTQ、Python 虚拟环境或缓存。</p>',
              '<h3>环境</h3><pre>python3.12 -m venv .venv\nsource .venv/bin/activate\npython -m pip install -r requirements.txt</pre>',
              '<h3>按需要选择运行模式</h3><pre># 只核对输入、counts 与结果算术\npython run_all.py --mode validate\n\n# 默认重跑 final 新增阶段 20、21、22\npython run_all.py\n\n# 重算标准化、降维和全部下游分析\npython run_all.py --mode analysis\n\n# 下载公开 unfiltered 整数矩阵，再完整重算\npython run_all.py --download\n\n# 只列出计划执行的步骤\npython run_all.py --mode analysis --list\n\n# 重新生成这份中文指南\npython scripts/32_build_guide.py</pre>',
              '<p><code>--download</code> 恢复的是约 650 MB 的 unfiltered count 文件，并不是下载并比对全部 FASTQ。完整重算需要数 GB 内存与额外磁盘空间。执行日志在 <code>results/logs/</code>。</p>',
              '<h3>关键结果放在哪里</h3>',
              '<table><thead><tr><th>路径</th><th>内容</th></tr></thead><tbody><tr><td><code>results/immune_candidates/</code></td><td>全部免疫成员、门槛失败、9 个通过候选、粒细胞检查与类型特异性图。</td></tr><tr><td><code>results/external/</code></td><td>外部 TPM、AAEL ID 匹配、时间对比与解剖信息。</td></tr><tr><td><code>results/tables/</code></td><td>原始探索、组成分解和深度抽样结果表。</td></tr><tr><td><code>provenance/</code></td><td>输入哈希、方法协议、检查记录和演讲时间安排。</td></tr></tbody></table>',
              '<h3>本指南使用的依据</h3>',
              '<p>数值来自 <code>provenance/final_report_content.json</code>、<code>immune_candidate_summary.json</code>、<code>external_comparison_summary.json</code> 和 <code>presentation_timing_and_script.json</code>。外部研究为 Vial 等（2025，Cell Genomics，10.1016/j.xgen.2025.100924）及 Hixson 等（2022，eLife，10.7554/eLife.76132）。参考文献全文列于英文报告。本指南没有网络字体、脚本或远程图片依赖。</p>',
              '</body></html>']
    text='\n'.join(parts)
    assert 'http' not in text  # Offline links and relative file paths only.
    assert '/Users/' not in text
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(text,encoding='utf-8')
    (prov/'chinese_guide_checks.json').write_text(json.dumps({
        'main_slides':9,'hidden_backup_slides_verified':hidden,
        'planned_seconds':340,'talk_limit_seconds':360,'qa_seconds':240,
        'qa_items':len(qa),'immune_source_members':603,'passing_candidates':9,
        'robust_reversals':0,'external_exact_IDs':4,
        'no_absolute_paths':True,'no_network_dependencies':True,
        'source_report_title':report['title'],'output':'deliverables/PROJECT_GUIDE_ZH.html'
    },indent=2,ensure_ascii=False))
    print(out.relative_to(root),out.stat().st_size)


if __name__=='__main__':
    main()
