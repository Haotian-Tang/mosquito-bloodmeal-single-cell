/* Optional slide authoring recipe. Analysis reproduction does not need Artifact Tool.
 * Requires @oai/artifact-tool, PRESENTATION_SKILL_DIR, ARTIFACT_PYTHON and
 * RUNTIME_NODE_MODULES from an authorized artifact runtime.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {PresentationFile,FileBlob} from '@oai/artifact-tool';
const ROOT=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const SKILL=process.env.PRESENTATION_SKILL_DIR;
if(!SKILL||!process.env.ARTIFACT_PYTHON)throw new Error('Set PRESENTATION_SKILL_DIR and ARTIFACT_PYTHON to the artifact runtime paths.');
const {makeNativeBulletParagraphs,applyPresentationChartFont,finalizePresentation}=await import(pathToFileURL(path.join(SKILL,'container_tools/artifact_tool_utils.mjs')).href);
const ref=path.join(ROOT,'provenance/Mosquito_Midterm_Design_Template.pptx');
const p=await PresentationFile.importPptx(await FileBlob.load(ref));
const cover=p.slides.items[0].copy(),body=p.slides.items[1].copy();
for(const slide of [...p.slides.items])slide.delete();
const blue='#164678',grey='#79849C',orange='#DC813A',teal='#187F89';
const pos=(left,top,width,height)=>({left,top,width,height});
function text(s,txt,x,y,w,h,size=30,bold=false,color=blue){
 const o=s.shapes.add({geometry:'textbox',position:pos(x,y,w,h),fill:'none',line:{fill:'none',width:0}});
 o.text=txt;o.text.style={typeface:'Calibri',fontSize:size,bold,color,autoFit:'none'};o.text.insets=0;return o;
}
function newSlide(title,isCover=false,appendix=false){
 const s=p.slides.addCopy(isCover?cover:body);
 for(const o of [...s.shapes.items]){
  if(!isCover&&['footer','slideNumber'].includes(o.placeholderType)){
   o.text=o.placeholderType==='footer'?'Mosquito final project':String(s.index+1);
   o.text.style={typeface:'Calibri',fontSize:13.33,color:grey,alignment:o.placeholderType==='footer'?'right':'left'};
  }else o.delete();
 }
 for(const o of [...s.images.items])o.delete();
 if(!isCover)text(s,title,60,87,1160,84,title.length>55?46:51);
 s.hidden=appendix;
 return s;
}
function bullets(s,items,x=70,y=230,w=1130,h=380,size=32,space=24){
 const o=text(s,'',x,y,w,h,size);
 o.text=makeNativeBulletParagraphs(items,{marginLeftPoints:20,hangingPoints:10,spaceAfterPoints:space});
 o.text.style={typeface:'Calibri',fontSize:size,color:blue,autoFit:'none'};return o;
}
async function figure(s,fp,x,y,w,h){s.images.add({blob:await fs.readFile(path.join(ROOT,fp)),contentType:'image/png',alt:path.basename(fp),fit:'contain',position:pos(x,y,w,h)});}
function table(s,values,x,y,w,h,widths,size=27){
 const t=s.tables.add({rows:values.length,columns:values[0].length,left:x,top:y,width:w,height:h,columnWidths:widths,values});
 t.borders.assign({style:'solid',fill:'#B6B6B6',width:.65});
 for(let r=0;r<values.length;r++){
  t.rows[r].height=h/values.length;
  for(let c=0;c<values[r].length;c++){
   const cell=t.getCell(r,c);cell.text.style={typeface:'Calibri',fontSize:size,color:blue,bold:r===0};cell.fill=r===0?'#F0E6CE':'#FFFFFF';
  }
 }
 return t;
}
function chart(s,type,config){
 // Six decimals preserve the displayed two-decimal evidence and fit Excel's
 // numeric precision. Full-precision source values remain in the CSV tables.
 config.series=config.series.map(series=>({...series,values:series.values.map(v=>Number(v.toFixed(6)))}));
 for(const axis of ['xAxis','yAxis'])if(typeof config[axis]?.title==='string')config[axis].title={text:config[axis].title,textStyle:{fontSize:24,fill:blue}};
 const c=s.charts.add(type,config);applyPresentationChartFont(c,{fontFamily:'Calibri'});return c;
}
const source='Vial et al., Cell Genomics (2025). https://doi.org/10.1016/j.xgen.2025.100924\nGSE281673 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673';
const hixson='Hixson et al., eLife (2022). https://doi.org/10.7554/eLife.76132\nBioProject PRJNA789580. Final published v2 supplements, exact AAEL-ID matching.';
const timed=[];
function notes(s,english,chinese,seconds=0,extra=''){
 s.speakerNotes.text=(seconds?`MAIN TALK ${seconds} seconds\n\n`:'Q&A BACKUP\n\n')+english+'\n\n中文说明\n'+chinese+'\n\nSources\n'+source+'\n'+extra;
 if(seconds)timed.push({slide:s.index+1,seconds,english,chinese});
}

let s=newSlide('',true);
text(s,'Gene expression and cell composition\nafter a mosquito bloodmeal',128,205,1080,180,55,false,'#E8C783');
text(s,'Haotian Tang',128,422,1050,45,29,false,'#FFFFFF');
text(s,'Biology and Omics final project',128,471,1050,42,26,false,'#FFFFFF');
text(s,'29 November 2026',128,517,1050,35,24,false,'#FFFFFF');
notes(s,'This project asks how gene expression differs after a mosquito bloodmeal, and how much of an apparent tissue change comes from the cells we captured.', '开场直接提出问题。这是公开数据的课程再分析，没有自行做湿实验。',10);

s=newSlide('Study question and experimental design');
text(s,'Does expression change within a cell type, or with the captured cell mixture?',65,195,1140,80,33,true);
table(s,[['Tissue','Day 2 cells','Day 7 cells'],['Midgut','7,512','6,935'],['Abdominal fat body','13,400','14,326']],100,300,1080,195,[440,320,320],29);
text(s,'Seven mosquitoes per day supply paired tissues in separate pools.',70,543,1130,70,28);
text(s,'14 mosquitoes in total. One library per tissue and day.',70,625,1130,42,26,true);
notes(s,'The source study sampled midgut and abdominal fat body at two and seven days after feeding. At each day, seven mosquitoes supplied both tissues, which were pooled separately. This gives four libraries and about forty-two thousand retained cells. The key question is whether an expression difference comes from changing cell proportions or changing expression inside a shared type. There is only one pool for each tissue and day, so this is exploratory.', '每个时间点7只蚊子，提供配对中肠和脂肪体，各自混样。两天合计14只、4个文库。个体信息在混样后不可恢复，不能把细胞数当生物学重复数。',40);

s=newSlide('Data quality and analysis');
await figure(s,'results/figures/midgut_qc_metrics_aligned.png',55,195,1170,350);
text(s,'42,173 atlas cells recovered from integer counts.',65,574,1150,40,29,true);
text(s,'CP10K normalization. Molecular checks at 500 and 1,000 UMIs.',65,626,1150,42,27);
notes(s,'I recovered the authors\' final cells from integer count matrices and checked their UMI and gene totals. The midgut libraries differ strongly in captured RNA counts, with median UMIs of seven hundred fifty-nine and two thousand seven hundred seven. That difference can reflect biology or capture and sequencing. I normalized expression and used exact molecular subsampling to check whether selected patterns depend on depth.', '这张图是作者最终保留细胞的QC分布，不是我们重新设过滤阈值。两个中肠文库UMI中位数759和2707。CP10K不把静息状态设为零。500/1000 UMI技术抽样不能替代生物学重复。',35);

s=newSlide('Temporal contrasts within a midgut cell type');
await figure(s,'results/figures/main_three_gene_story.png',50,197,1180,399);
text(s,'Selected digestive genes decrease while GAM1 increases in EC-like 1.',65,629,1150,45,28,true);
notes(s,'First, I reproduced selected patterns in the reference enterocyte-like population EC-like one. Lipase and CHYM decrease, while GAM1, which encodes the antimicrobial peptide gambicin, increases. These are known-style findings from the original atlas, not new discoveries. The panels use different vertical scales, and each line joins only two observed means. Three genes also do not establish that digestion universally switches off while immunity switches on.', '这里属于复现。GAM1是抗菌肽gambicin的基因。三个图的纵轴尺度不同，连线不代表连续时间轨迹，也不能泛化为所有消化下降、免疫上升。',40);

s=newSlide('Captured composition changes the interpretation');
text(s,'LRIM16 (AAEL008658) in the common fat-body compartment',65,185,1150,45,28,true);
chart(s,'bar',{position:pos(65,260,650,325),categories:['Observed mixture','Fixed mixture'],series:[{name:'Day 7 versus day 2',values:[.6812216489751155,.1594060097534562],fill:teal}],hasLegend:false,barOptions:{direction:'column',gapWidth:150},yAxis:{min:0,max:.8,majorUnit:.2,numberFormatCode:'0.0',title:'Regularized log2 ratio',textStyle:{fontSize:21,fill:blue},majorGridlines:{fill:'#DCE3E8',width:1}},xAxis:{textStyle:{fontSize:24,fill:blue}},dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:27,fill:blue}},chartFill:'none',plotAreaFill:'none'});
text(s,'Captured granulocytes\n8.5% at day 2\n18.4% at day 7',775,286,420,150,31,true);
text(s,'Holding type proportions fixed makes the aggregate increase smaller.',775,468,420,115,29);
text(s,'Illustrative example. The common-mixture detection gate fails at 500 UMIs.',65,642,1150,40,23);
notes(s,'I then held the cell-type proportions fixed at the average of the two days. For LRIM16, the observed log-two contrast falls from zero point six eight to zero point one six. The captured granulocyte fraction rises from eight point five to eighteen point four percent and explains much of the aggregate change. This is mixture accounting, not evidence of true granulocyte expansion. I also retained a failed check: this gene does not meet the common-mixture detection requirement at five hundred UMIs.', '这是固定细胞比例的重加权，不是实验干预。分解在线性平均CP10K上进行，柱图展示加1伪计数后的log2比值。LRIM16在共同脂肪体混合样本500 UMI检测率门槛未通过；这个失败不等于它在粒细胞内部检测率低。',55);

s=newSlide('Immune genes change in different directions');
chart(s,'bar',{position:pos(65,213,1145,378),categories:['C-type lysozyme','VLG-1','LRIM16'],series:[{name:'Day 2',values:[1.6539220572215705,1.6326916215641827,8.247261060568706],fill:orange},{name:'Day 7',values:[.5235877934197893,4.125023836153913,9.580868141373642],fill:teal}],hasLegend:true,legend:{position:'bottom',textStyle:{fontSize:24,fill:blue}},barOptions:{direction:'column',grouping:'clustered',gapWidth:85},yAxis:{min:0,max:11,majorUnit:2,title:'Mean CP10K',textStyle:{fontSize:22,fill:blue},majorGridlines:{fill:'#E0E5EA',width:1}},xAxis:{textStyle:{fontSize:25,fill:blue}},dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:24,fill:blue}},chartFill:'none',plotAreaFill:'none'});
text(s,'Directions persist at 500 and 1,000 UMIs with five draws each.',65,618,1150,42,28,true);
text(s,'Author-labeled granulocytes. These genes are not granulocyte-specific.',65,668,1150,30,22);
notes(s,'The final analysis screened six hundred three source immune-set genes. Nine annotated candidates passed the exploratory effect, detection and depth rules. In captured granulocytes, C-type lysozyme decreases, VLG-one increases, and LRIM-sixteen changes modestly. These directions persist in every technical draw at both target depths. All the granulocytes qualify at one thousand UMIs, so the check compares the same cells. This shows mixed gene-specific patterns, not uniform immune activation or independently validated mechanisms.', '新final分析。603个来源免疫成员，151满足原始检测与表达门槛，22有效应，17有信息性注释，9通过深度与方向规则。LYSC4下降，VLG-1升高，LRIM16小幅升高。所有3683个粒细胞都符合1000 UMI条件，所以此处不改变细胞子集。VLG-1产品注释仍不明确，不推断抗病毒功能。',55);

s=newSlide('Independent data provide earlier gut context');
text(s,'Published bulk-gut TPM summaries from Hixson et al. (2022)',65,185,1150,45,28);
chart(s,'bar',{position:pos(65,250,1115,340),categories:['Lipase 1','CHYM','GAM1','LRIM16'],series:[{name:'24 to 48 hours',values:[-6.649981004863629,-7.655344016050606,.5476681494368429,-.4208834908889241],fill:teal}],hasLegend:false,barOptions:{direction:'bar',gapWidth:75},yAxis:{min:-9,max:3,majorUnit:3,title:'Regularized log2 TPM ratio',textStyle:{fontSize:22,fill:blue},majorGridlines:{fill:'#E0E5EA',width:1}},xAxis:{position:'left',tickLabelPosition:'low',textStyle:{fontSize:27,fill:blue}},dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:25,fill:blue}},chartFill:'none',plotAreaFill:'none'});
text(s,'No day-7 measurement or fat-body granulocyte comparison.',65,630,1150,45,28,true);
notes(s,'I also checked independent published bulk-gut data. From twenty-four to forty-eight hours, Lipase and CHYM decrease while GAM1 increases, providing context for the selected gut patterns. LRIM-sixteen instead decreases. I kept that disagreement. These data use another assay and blood source, and end at day two. They therefore provide early temporal and anatomical context, not validation of our day-two to day-seven fat-body result.', '独立Hixson数据包含糖喂和鸡血后4–6、24、48小时，只有已发表TPM汇总。4/5候选AAEL ID精确匹配，AAEL023187缺少于所选表不等于不表达。LRIM16在整肠中下降，不能验证脂肪体组成发现。',45,hixson);

s=newSlide('What the project adds');
table(s,[['Part','Completed work'],['Atlas reanalysis','Integer-count recovery and selected known expression patterns'],['Composition extension','Observed and fixed-mixture contrasts with technical checks'],['Final additions','9 immune candidates, granulocyte checks and independent gut context']],65,220,1150,300,[340,810],28);
text(s,'One pooled library per tissue and day limits biological inference.',65,585,1150,70,31,true);
notes(s,'The contribution has three parts. The atlas recovery and selected gene plots are reanalysis. The composition decomposition was developed around the midterm. The new final work adds an auditable immune-candidate screen, checks inside granulocytes and an independent comparison. The code keeps failures and missing genes, and includes integer counts, an executed notebook and run modes. The main experimental limitation remains one pool per condition.', '区分复现和自己的扩展：不是把论文已知发现改名为新发现。代码默认重跑20/21/22新增阶段；另有下游重算和原始矩阵恢复模式。9个候选不等于9个生物学显著DEGs。',35);

s=newSlide('Conclusions');
bullets(s,['Captured cell composition explains part of some aggregate expression differences.','Selected immune-set genes show different directions within the same reference type.','Independent pools are needed to establish reproducible time effects.'],70,225,1130,370,34,29);
notes(s,'The conclusion is that cell mixture and gene-specific within-type patterns should be examined together. The current results identify candidates and interpretation limits. Independent pools are needed to determine which time effects reproduce biologically.', '收尾只说数据支持的结论。不要说找到了新免疫机制或验证了真实细胞扩增。剩余时间用于Q&A，后面的隐藏页是备份。',25);

s=newSlide('Appendix  Reference cell classes',false,true);
await figure(s,'results/final_figures/midgut_broad_reference_umap.png',40,195,600,450);
await figure(s,'results/final_figures/fatbody_broad_reference_umap.png',650,195,590,450);
text(s,'Grouped author labels for display. UMAP does not separate day from library effects.',65,663,1150,35,23);
notes(s,'The original13 midgut and16 fat-body reference types are grouped visually here. Coordinates come from recomputed, unintegrated UMAP.','这些是作者标签的显示分组，不是我们重新发现的细胞类别。UMAP分离不能证明时间效应。');

s=newSlide('Appendix  Decomposition on the linear scale',false,true);
text(s,'Δ = Σₖ pₖ₇ μₖ₇ − Σₖ pₖ₂ μₖ₂ = C + W',75,220,1120,70,38,true);
text(s,'C = Σₖ (pₖ₇ − pₖ₂)(μₖ₇ + μₖ₂)/2',75,322,1120,70,37);
text(s,'W = Σₖ (pₖ₇ + pₖ₂)(μₖ₇ − μₖ₂)/2',75,424,1120,70,37);
text(s,'p denotes a captured type fraction. μ denotes mean linear CP10K.',75,545,1120,50,28);
text(s,'Common types have ≥100 cells at both times. Fractions renormalize within that scope.',75,613,1120,60,25);
notes(s,'The midpoint standardization produces a standardized endpoint difference equal to W. The exact identity is on linear means, not on displayed log2 ratios.','C是组成项，W是同一参考类型内的表达项。共同范围中肠6类、脂肪体11类。两项均为关联记账，不是因果中介。');

s=newSlide('Appendix  Candidate and technical rules',false,true);
table(s,[['Rule','Implementation'],['Scope','603 source immune members in the common fat-body compartment'],['Original eligibility','Mean CP10K ≥0.5 and detection ≥10% at either endpoint'],['Effect and annotation','|Observed or fixed log2 ratio| ≥0.5 and informative annotation'],['Depth checks','≥4/5 eligible draws preserve both directions at both targets'],['Interpretation','9 exploratory candidates. No biological FDR or confidence interval']],65,210,1150,370,[330,820],26);
text(s,'The final prioritization rules are post-midterm and exploratory.',65,632,1150,45,27,true);
notes(s,'The rules were written after inspecting earlier decomposition outputs, so they are not preregistered. Failed gates remain in the full603-row audit.','筛选链603→151→22→17→9。技术规则不提供生物学FDR。完整失败原因保留。');

s=newSlide('Appendix  Candidate contrasts and depth checks',false,true);
const candidateRows=JSON.parse(await fs.readFile(path.join(ROOT,'provenance/artifact_native_table_evidence.json'),'utf8'));
table(s,[['Candidate','Observed','Fixed','Fixed 500','Fixed 1,000'],...candidateRows.map(r=>[r.display_label,...['observed_log2_ratio','standardized_log2_ratio','median_standardized_log2_ratio_at_500','median_standardized_log2_ratio_at_1000'].map(k=>Number(r[k]).toFixed(2))])],65,210,1150,440,[460,170,170,175,175],23);
text(s,'Technical medians, five draws per target. These are exploratory candidates.',65,672,1150,30,22);
notes(s,'The grey effect-eligible genes fail annotation or technical rules. LRIM16 stays in the figure as a comparison despite its failed common-mixture gate.','这里解释技术稳定与生物学验证的区别。所有基因的C/W、检测、深度方向都在表中。');

s=newSlide('Appendix  External comparison scope',false,true);
table(s,[['Feature','Single-cell study','Independent context'],['Tissue','Midgut and fat body','Bulk gut and gut regions'],['Timing','Day 2 and day 7','Sugar-fed, 4–6, 24, 48 h'],['Blood source','Rabbit erythrocytes','Chicken bloodmeal'],['Measurements used','Per-cell integer counts','Published condition TPM summaries'],['Suitable claim','Exploratory D2–D7 contrasts','Earlier temporal and anatomical context']],65,205,1150,370,[260,445,445],25);
text(s,'AAEL023187 is absent from selected curated panels. Its expression status is unknown.',65,621,1150,60,25);
notes(s,'Different tissues and time windows prevent direct validation. Absolute TPM and CP10K values cannot be compared as the same scale.','外部研究有重复，但当前提取的是汇总TPM，不能把这些数送入DESeq2。需要独立重复的原始计数矩阵与匹配设计。',0,hixson);

s=newSlide('Appendix  Experimental units and inference',false,true);
bullets(s,['Each tissue-day has one independently processed pool.','Seven pooled mosquitoes do not provide seven measured replicates.','Cells and molecule draws share their source library.','Time and library are confounded, so biological time-effect dispersion is unidentified.'],70,220,1130,370,31,20);
text(s,'Cell-level p-values cannot establish a reproducible time effect in this design.',70,640,1130,42,26,true);
notes(s,'A cell-level comparison can describe the captured cells but cannot estimate independent between-pool variation for day. DESeq2 does not support the current unreplicated design. Memento does not remove this confounding.','换成Wilcoxon、DESeq2或memento都不会创造独立文库。研究问题若只限于这两个观测细胞集合，统计解释不同，但不能推广为重复时间效应。',0,'Zimmerman et al.2021 https://doi.org/10.1038/s41467-021-21038-1\nDESeq2 https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html');

s=newSlide('Appendix  References',false,true);
const refs=[['Vial et al. 2025','Cell Genomics 5:100924','doi.org/10.1016/j.xgen.2025.100924'],['Hixson et al. 2022','eLife 11:e76132','doi.org/10.7554/eLife.76132'],['Wolf et al. 2018','Genome Biology 19:15','doi.org/10.1186/s13059-017-1382-0'],['Zimmerman et al. 2021','Nature Communications 12:738','doi.org/10.1038/s41467-021-21038-1'],['DESeq2 documentation','Bioconductor, accessed 29 November 2026','bioconductor.org/packages/DESeq2']];
for(let i=0;i<refs.length;i++){text(s,refs[i][0]+'   '+refs[i][1],70,200+i*88,1130,34,28,true);text(s,refs[i][2],70,240+i*88,1130,32,24);}
notes(s,'Primary sources and analysis documentation. Public count accession GSE281673. External BioProject PRJNA789580.','完整文献和精确下载来源在报告及provenance文件中。',0,hixson);

const build=path.join(ROOT,'.build/slides');await fs.mkdir(build,{recursive:true});
await fs.writeFile(path.join(ROOT,'provenance/presentation_timing_and_script.json'),JSON.stringify({main_slides:9,backup_slides:7,allocated_seconds:timed.reduce((a,b)=>a+b.seconds,0),talk_limit_seconds:360,qa_seconds:240,slides:timed},null,2));
await fs.writeFile(path.join(build,'deck_inspect.ndjson'),(await p.inspect({kind:'slide,textbox,image,table,chart,notes',maxChars:180000})).ndjson);
for(let i=0;i<p.slides.items.length;i++)await fs.writeFile(path.join(build,`slide-${String(i+1).padStart(2,'0')}.png`),new Uint8Array(await(await p.export({slide:p.slides.items[i],format:'png',scale:1})).arrayBuffer()));
const candidate=path.join(build,'candidate.pptx');await(await PresentationFile.exportPptx(p)).save(candidate);
const result=await finalizePresentation({workspaceDir:ROOT,candidatePath:candidate,finalPath:path.join(ROOT,'deliverables/Mosquito_Final_Presentation.pptx'),pythonExecutable:process.env.ARTIFACT_PYTHON,integrityValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_package_integrity.py'),layoutValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_layout_geometry.py'),layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-heading-fit','--validate-bullet-geometry',...([2,8,12,13,14].flatMap(n=>['--require-native-table-slide',String(n)]))],explicitTotalSlideCount:16,requiredNativeTableOwnerSlides:[2,8,12,13,14],requiredNativeChartOwnerSlides:[5,6,7],materializeLiteralChartWorkbooks:true,fontPolicy:{basis:'reference',families:['Calibri','Aptos'],referencePath:ref,referenceSha256:crypto.createHash('sha256').update(await fs.readFile(ref)).digest('hex')},verifyArtifactToolImport:true,receiptPath:path.join(build,'validation-'+Date.now()+'.json')});
console.log(JSON.stringify({final:result.finalPath,slides:16,main:9,backup:7,seconds:timed.reduce((a,b)=>a+b.seconds,0)}));
