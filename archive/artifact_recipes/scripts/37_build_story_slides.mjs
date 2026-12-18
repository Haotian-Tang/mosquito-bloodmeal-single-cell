/* Revised six-minute narrative. Reuses the existing deck's master and style. */
import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {PresentationFile,FileBlob} from '@oai/artifact-tool';

const ROOT=process.env.MOSQUITO_PROJECT_ROOT??path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const SKILL=process.env.PRESENTATION_SKILL_DIR;
if(!SKILL||!process.env.ARTIFACT_PYTHON)throw new Error('Set the bundled artifact runtime environment.');
const {applyPresentationChartFont,finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const SOURCE=ROOT+'/deliverables/Mosquito_Final_Presentation_Dec08_v2.pptx';
const build=ROOT+'/.build/story_v3';await fs.mkdir(build,{recursive:true});
const d=JSON.parse(await fs.readFile(ROOT+'/provenance/story_v3_data.json','utf8'));
const p=await PresentationFile.importPptx(await FileBlob.load(SOURCE));
const cover=p.slides.items[0].copy(),body=p.slides.items[7].copy();
for(const s of [...p.slides.items])s.delete();
const blue='#164678',teal='#187F89',orange='#DC813A',gray='#738594',light='#E7EDF1',white='#FFFFFF',gold='#E8C783';
const pos=(left,top,width,height)=>({left,top,width,height});
const notes=[];const chartOwners=[];const tableOwners=[];
function text(s,v,x,y,w,h,size=30,bold=false,color=blue,align='left'){
  const o=s.shapes.add({geometry:'textbox',position:pos(x,y,w,h),fill:'none',line:{fill:'none',width:0}});
  o.text=v;o.text.style={typeface:'Calibri',fontSize:size,bold,color,alignment:align,autoFit:'none'};o.text.insets=0;return o;
}
function shape(s,geometry,x,y,w,h,fill=white,stroke='none',width=0){return s.shapes.add({geometry,position:pos(x,y,w,h),fill,line:{fill:stroke,width}});}
function line(s,x1,y1,x2,y2,color=gray,width=2,arrow=false){
  return s.shapes.add({geometry:'connector',kind:'straight',position:pos(Math.min(x1,x2),Math.min(y1,y2),Math.abs(x2-x1),Math.abs(y2-y1)),line:{fill:color,width},tail:arrow?{type:'triangle',width:'sm',length:'sm'}:{type:'none'}});
}
async function image(s,rel,x,y,w,h){s.images.add({blob:await fs.readFile(ROOT+'/'+rel),contentType:'image/png',alt:rel.split('/').pop(),fit:'contain',position:pos(x,y,w,h)});}
function slide(title,{isCover=false,backup=false}={}){
 const s=p.slides.addCopy(isCover?cover:body);s.hidden=backup;
 for(const o of [...s.shapes.items]){
  if(!isCover&&['footer','slideNumber'].includes(o.placeholderType)){
    o.text=o.placeholderType==='footer'?'Mosquito final project':String(p.slides.items.length);
    o.text.style={typeface:'Calibri',fontSize:13.33,color:'#79849C',alignment:o.placeholderType==='footer'?'right':'left'};
  }else o.delete();
 }
 for(const o of [...s.images.items])o.delete();
 if(s.tables.items.length||s.charts.items.length)throw new Error('Choose a source layout without a table or chart.');
 if(!isCover)text(s,title,60,85,1160,84,title.length>55?42:45);
 return s;
}
function note(s,title,seconds,english,chinese,sources=''){
 const i=p.slides.items.indexOf(s)+1;
 s.speakerNotes.text=(s.hidden?'Q&A BACKUP':`MAIN TALK ${seconds} seconds`)+`\n\n${english}\n\n中文说明\n${chinese}\n\nSources\n${sources||'Vial et al.2025, doi:10.1016/j.xgen.2025.100924; GEO GSE281673. Own reanalysis: scripts/07_composition_state.py; results/tables/extension_*; provenance/story_v3_data.json.'}`;
 notes.push({slide:i,title,seconds,backup:s.hidden,english,chinese});
}
function table(s,values,x,y,w,h,widths,font=25){
 const t=s.tables.add({rows:values.length,columns:values[0].length,left:x,top:y,width:w,height:h,columnWidths:widths,values});
 t.borders.assign({style:'solid',fill:'#B6C4CF',width:.7});
 for(let r=0;r<values.length;r++){
  t.rows[r].height=h/values.length;
  for(let c=0;c<values[r].length;c++){
   const cell=t.getCell(r,c);cell.fill=r===0?'#F0E6CE':white;cell.text.style={typeface:'Calibri',fontSize:font,color:blue,bold:r===0};
  }
 }
 tableOwners.push(p.slides.items.length);return t;
}
function chart(s,config){
 // The editable Excel snapshot supports 15 significant digits. Keep scientific
 // precision in story_v3_data.json and round only chart caches to six decimals.
 const cfg=structuredClone(config);cfg.series=cfg.series.map(g=>({...g,values:g.values.map(v=>Number(v.toFixed(6)))}));
 const c=s.charts.add('bar',cfg);applyPresentationChartFont(c,{fontFamily:'Calibri'});chartOwners.push(p.slides.items.length);return c;
}
function tube(s,x,y,color){
 shape(s,'roundRect',x,y,42,73,'#F6FAFC',blue,2);
 shape(s,'roundRect',x+5,y+31,32,37,color);
 shape(s,'rect',x-3,y-5,48,12,blue);
}
function cell(s,x,y,isImmune,dots=3){
 shape(s,'ellipse',x,y,47,47,isImmune?'#F9E2D1':'#E5EBEF',isImmune?orange:'#A5B5C1',2);
 if(isImmune)for(let j=0;j<dots;j++)shape(s,'ellipse',x+12+(j%3)*8,y+13+Math.floor(j/3)*8,4.5,4.5,teal);
}
function cellGroup(s,x,y,nImmune,dots){for(let j=0;j<6;j++)cell(s,x+(j%3)*58,y+Math.floor(j/3)*60,j<nImmune,dots);}

// Cover.
{
 const s=slide('',{isCover:true});
 text(s,'Interpreting immune RNA after\na mosquito bloodmeal',110,215,1080,150,54,false,gold);
 text(s,'Cell mixture and expression within cell types',110,392,1080,55,30,false,white);
 text(s,'Haotian Tang',110,488,1080,43,28,false,white);
 text(s,'Biology and Omics final project\n8 December 2026',110,543,1080,85,25,false,white);
 note(s,'Interpreting immune RNA after a mosquito bloodmeal',12,
 'I asked why an immune-associated RNA signal changes after a mosquito bloodmeal. Does the sample contain a different mix of cells, or do similar cells express more RNA?',
 '主线：吸血后两个时间点的免疫相关 RNA 差异，来自捕获细胞构成，还是同类细胞内部的相对表达变化？本项目是公开数据再分析。');
}
// Background and experimental design in one original scientific schematic.
{
 const s=slide('A bloodmeal links digestion, egg production and defense');
 text(s,'Female Aedes aegypti use nutrients from blood to develop eggs.',70,170,1140,42,29);
 await image(s,'assets/feedback_v3/membrane_feeder_2x.png',60,262,205,185);
 text(s,'Rabbit red-cell\nmeal',40,455,250,64,24,true,blue,'center');
 text(s,'Membrane feeding\n37 °C',40,526,250,57,23,false,blue,'center');
 line(s,270,365,315,365,gray,2.5,true);
 line(s,325,295,325,460,gray,2);
 line(s,325,295,355,295,gray,2,true);line(s,325,460,355,460,gray,2,true);
 text(s,'Day 2',370,232,160,38,28,true,orange,'center');
 text(s,'Day 7',370,407,160,38,28,true,teal,'center');
 await image(s,'assets/feedback_v3/mosquito_2x.png',390,270,120,92);
 await image(s,'assets/feedback_v3/mosquito_2x.png',390,445,120,92);
 text(s,'7 females',370,355,160,38,27,true,blue,'center');
 text(s,'7 females',370,530,160,38,27,true,blue,'center');
 line(s,535,320,590,320,gray,2.5,true);line(s,535,495,590,495,gray,2.5,true);
 text(s,'Midgut pools',590,232,170,38,25,true,orange,'center');
 text(s,'Fat-body pools',760,232,190,38,25,true,teal,'center');
 tube(s,650,283,orange);tube(s,831,283,teal);
 tube(s,650,458,orange);tube(s,831,458,teal);
 text(s,'7 organs / pool',602,371,310,36,24,false,blue,'center');
 text(s,'7 organs / pool',602,546,310,36,24,false,blue,'center');
 line(s,929,320,964,320,gray,2,true);line(s,929,495,964,495,gray,2,true);
 line(s,975,320,975,495,gray,2);line(s,975,404,1004,404,gray,2,true);
 for(let j=0;j<9;j++)shape(s,'ellipse',1030+(j%3)*35,275+Math.floor(j/3)*35,23,23,j%2?teal:orange);
 text(s,'10x scRNA-seq',1002,408,220,44,28,true,blue,'center');
 text(s,'42,173 cells\nafter quality control',1000,462,225,84,26,false,blue,'center');
 shape(s,'rect',65,598,1150,2,'#D9E2E8');
 text(s,'Midgut: blood digestion and local defense',70,614,585,40,25,false,orange);
 text(s,'Fat body: nutrients, yolk proteins and defense',650,614,575,40,25,false,teal);
 text(s,'Same seven females supply both tissues each day. Four pooled libraries. No unfed control.',70,664,1140,30,20);
 note(s,'Bloodmeal background and experimental design',70,
 'Female Aedes aegypti use a bloodmeal to develop eggs. The midgut digests the meal and provides local defense. The abdominal fat body supports nutrient handling, yolk proteins and immune functions. The source study fed mosquitoes a rabbit red-cell meal through an artificial membrane feeder. At day two and day seven, the authors collected seven females. The same seven females supplied both tissues, which they pooled separately. This produced four libraries and just over forty-two thousand retained cells. There was one pool per tissue and day, with no unfed control. I focus on the fat-body preparation because it contains both metabolic cells and immune granulocytes.',
 '先解释器官功能，再解释实验。人工膜饲喂器装兔红细胞配制血餐，不是活兔叮咬实验。每个时间点7只不同雌蚊，每只同时提供配对中肠和腹部脂肪体组织；两种组织分别混池，共4个文库。42,173是质控后细胞数。比较Day2与Day7，不能称为吸血前后比较。腹部脂肪体制备还包含附着组织。',
 'Vial et al.2025 https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/ Results and STAR Methods: washed rabbit erythrocytes with supplemented L-15, Hemotek at37C,15min. Seven paired midguts/fat bodies per day. Original vector illustrations in assets/feedback_v3; not a BioRender export.');
}
// Explain the question before showing any result.
{
 const s=slide('Why can an immune RNA signal increase?');
 text(s,'Different cell proportions and different RNA levels can give similar tissue averages.',70,173,1140,60,29);
 text(s,'A different captured cell mix',75,251,525,46,31,true,orange);
 text(s,'Higher relative RNA within a type',685,251,530,46,31,true,teal);
 text(s,'Day 2',93,305,180,35,25,false,blue,'center');text(s,'Day 7',367,305,180,35,25,false,blue,'center');
 text(s,'Day 2',703,305,180,35,25,false,blue,'center');text(s,'Day 7',977,305,180,35,25,false,blue,'center');
 cellGroup(s,95,352,2,3);cellGroup(s,369,352,4,3);line(s,290,400,344,400,gray,2,true);
 cellGroup(s,705,352,2,3);cellGroup(s,979,352,2,7);line(s,900,400,954,400,gray,2,true);
 text(s,'More gene-expressing cells\nin the captured sample',75,494,530,84,28,false,blue,'center');
 text(s,'More relative RNA\nin similar cells',685,494,530,84,28,false,blue,'center');
 text(s,'Our analysis compares both days using the same cell-type proportions.',75,602,1140,58,30,true);
 text(s,'Illustration. RNA unit: per-cell counts normalized to 10,000 captured molecules (CP10K).',75,668,1140,28,20);
 note(s,'Captured cell mix versus within-type relative RNA',60,
 'Here are the two possibilities. In the left illustration, the orange cells express our gene. If they make up a larger fraction of the sample, the average signal increases even when each orange cell stays the same. On the right, the cell mix stays the same, but expression increases within a type. I separated these components by comparing both days with the same reference cell proportions. Expression is relative: each cell is normalized to ten thousand captured molecules, called CP10K. This does not measure absolute RNA per cell. Similarly, captured proportions do not tell us the absolute number of cells inside a mosquito.',
 '这页直接解释more mRNA or more cells。左边：表达该基因的类型比例增加，即使每个细胞不变，总体均值也会上升。右边：构成不变，同类细胞内部相对表达上升。固定细胞构成后的比较用两天比例的平均值作共同权重。CP10K是每细胞宿主UMI总数缩放到1万，避免把更深测序当更高相对表达。这不是绝对mRNA测量。图中细胞和RNA点是解释性示意，不是实际计数。');
}
// Result1 links the single-cell map to the composition question.
{
 const s=slide('Captured granulocytes are more frequent on day 7');
 text(s,'Granulocytes are immune cells recovered with the abdominal fat-body preparation.',70,173,1140,58,29);
 await image(s,'results/story_v3/fatbody_granulocytes_umap.png',65,253,550,330);
 shape(s,'ellipse',88,588,13,13,orange);text(s,'Granulocytes',110,578,220,35,25);
 shape(s,'ellipse',336,588,13,13,'#C9D3DA');text(s,'Other types',357,578,220,35,25);
 chart(s,{position:pos(675,245,505,350),categories:['Day 2','Day 7'],series:[{name:'Captured granulocytes',values:[d.day2.granulocyte_percent,d.day7.granulocyte_percent],fill:orange}],
  hasLegend:false,barOptions:{direction:'column',grouping:'clustered',gapWidth:150},
  dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.0"%"',textStyle:{fontSize:27,fill:blue,bold:true}},
  xAxis:{textStyle:{fontSize:27,fill:blue}},yAxis:{min:0,max:25,majorUnit:5,title:{text:'Captured cells (%)',textStyle:{fontSize:23,fill:blue}},numberFormatCode:'0',textStyle:{fontSize:23,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 text(s,'Each dot is one cell. Nearby cells have similar RNA profiles.',75,626,1140,37,25);
 text(s,'Same 11 reference types: 13,233 cells on day 2 and 13,915 on day 7. Fractions describe capture.',75,670,1140,28,20);
 note(s,'Captured granulocyte proportion',55,
 'First, the captured cell mixture changes. Each dot in this map is a cell, and nearby dots have similar RNA profiles. Orange marks granulocytes, an immune-cell type. Within the eleven reference types represented well on both days, their fraction rises from eight point five to eighteen point four percent. This gives a concrete reason why an immune-cell marker might increase in the tissue average. However, these are captured fractions. Different recovery or capture can also change them, so this is not evidence that the mosquito produced twice as many immune cells.',
 '新结果先回答细胞构成有没有变化。UMAP沿用已有未整合坐标，只改为突出粒细胞，没有重新计算或生成新类型。比例的分母限定为两天各至少100个细胞的11种共同参考类型：D2为1129/13233=8.53%，D7为2554/13915=18.35%。不能将这些分母与全图谱13400/14326混用。比例变化可能包含捕获与组织制备差异，不能称为体内粒细胞数量翻倍。');
}
// Result2 directly answers the research question with two audited genes.
{
 const s=slide('Similar RNA increases have different components');
 text(s,'NimB2 is an immune-cell marker. VLG-1 is an immune-associated gene.',70,172,1140,55,29);
 const barGenes=[...d.genes].reverse();
 chart(s,{position:pos(60,249,1150,320),categories:barGenes.map(g=>g.label),series:[
   {name:'Captured cell mixture',values:barGenes.map(g=>g.mixture),fill:orange},
   {name:'Within cell types',values:barGenes.map(g=>g.within),fill:teal}],
  hasLegend:true,legend:{position:'bottom',textStyle:{fontSize:24,fill:blue}},
  barOptions:{direction:'bar',grouping:'stacked',overlap:100,gapWidth:115},
  dataLabels:{showValue:true,position:'center',numberFormatCode:'0.00',textStyle:{fontSize:25,fill:white,bold:true}},
  xAxis:{textStyle:{fontSize:30,fill:blue}},yAxis:{min:0,max:5.5,majorUnit:1,title:{text:'Day 7 minus day 2 mean relative RNA (CP10K)',textStyle:{fontSize:24,fill:blue}},numberFormatCode:'0',textStyle:{fontSize:23,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 text(s,'NimB2: larger mixture contribution',75,599,550,50,28,true,orange);
 text(s,'VLG-1: mainly within-type change',650,599,565,50,28,true,teal);
 text(s,'Descriptive accounting across 11 types. Both patterns persist at matched 500 and 1,000 UMIs.',75,668,1140,28,20);
 note(s,'Similar increases, different components',100,
 'Now we can ask how much of a gene signal comes from each component. These bars show the increase in mean relative RNA from day two to day seven. Orange is the captured-mixture component. Teal is the within-type expression component. NimB2 is an immune-cell marker. Its average increases by about four point nine CP10K units. About three point one units belong to the mixture component, and one point eight to expression within types. VLG-one increases by a similar amount, about four point four units. Here, only zero point six belongs to mixture, while three point eight remains within types. So two similar overall increases have different explanations in these samples. The distinction persists when every cell contributes the same number of captured molecules. These components describe the observed data. They do not prove a causal time response or increased immune activity.',
 '本页是主结果：比较两个总体增加相近的免疫相关基因。NimB2总变化+4.867=构成项+3.088与同类细胞内项+1.778；VLG1为+4.379=+0.606与+3.773，单位都是线性平均每细胞CP10K。该恒等式使用对称中点权重，不是因果解释、方差分解或显著性检验。NimB2不独属于粒细胞，所以不能把整个构成项说成仅由粒细胞增加导致。同类型内部项也可能包括未拆分的细胞状态和文库差异。所有27148个细胞均可进入500和1000UMI匹配；每个深度5次抽样，两基因均保持正方向且C/W大小关系不变。');
}
// Concrete conclusions, with the measurement limit and next experiment.
{
 const s=slide('What changes in the observed immune RNA landscape?');
 shape(s,'ellipse',75,224,48,48,orange);text(s,'1',75,228,48,40,29,true,white,'center');
 text(s,'The day-7 fat-body sample contains a larger captured granulocyte fraction: 18.4%, compared with 8.5% on day 2.',150,214,1030,125,34);
 shape(s,'ellipse',75,384,48,48,teal);text(s,'2',75,388,48,40,29,true,white,'center');
 text(s,'NimB2 is more sensitive to the cell mixture. Most of the VLG-1 increase remains within the same reference cell types.',150,374,1030,125,34);
 text(s,'Next: independent mosquito pools and direct immune-cell counts.',75,569,1135,65,29,true);
 text(s,'Relative RNA and captured proportions. One pool per day cannot establish a reproducible time effect.',75,655,1140,45,21);
 note(s,'Meaningful conclusions and next step',50,
 'The day-seven fat-body sample contains a larger captured fraction of immune granulocytes. But a stronger immune-associated RNA signal has more than one source. NimB2 is more sensitive to the captured mixture, while VLG-one increases mainly within the same reference cell types. Our contribution is to separate these components, instead of treating every tissue-level increase as a change inside the cells. To test whether this reflects a reproducible mosquito response, the next experiment needs independent pools and direct immune-cell counts. These data alone do not establish stronger immunity.',
 '结论只讲主讲图真正支持的结果，不再加入未展示的消化或Cuticle故事。生物学含义是：较晚时间点的脂肪体制备中捕获免疫细胞比例及同类细胞的免疫相关RNA共同改变；不同基因的构成敏感性不同。不能断言免疫功能增强、绝对mRNA增加、粒细胞增殖，或时间造成这些变化。新增探索是对表达变化做构成与类型内项的量化，而不是宣称首次发现新的免疫亚群。');
}
{
 const s=slide('References');
 text(s,'Vial et al. (2025). Single-cell transcriptional landscapes of Aedes aegypti midgut and fat body after a bloodmeal. Cell Genomics 5, 100924.\nhttps://doi.org/10.1016/j.xgen.2025.100924',75,202,1120,130,27);
 text(s,'Public single-cell data: GEO GSE281673\nhttps://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673',75,354,1120,83,27);
 text(s,'Wolf et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. Genome Biology 19, 15.\nhttps://doi.org/10.1186/s13059-017-1382-0',75,458,1120,105,27);
 text(s,'Squair et al. (2021). Confronting false discoveries in single-cell differential expression. Nature Communications 12, 5692.\nhttps://doi.org/10.1038/s41467-021-25960-2',75,579,1120,106,27);
 note(s,'References',2,'These are the study, data and analysis-method references.','文献页只短暂停留，不逐条朗读。');
}
{
 const s=slide('',{isCover:true});text(s,'Thank you',110,250,1080,110,76,false,gold);text(s,'Questions?',110,390,1080,65,36,false,white);
 note(s,'Thank you',3,'Thank you. I am happy to take questions.','停留此页，进入4分钟Q&A。后面四页隐藏备份。');
}
// Hidden, focused Q&A support, rather than more main-talk results.
{
 const s=slide('Q&A: the pattern survives molecule-depth matching',{backup:true});
 await image(s,'results/story_v3/two_gene_depth_check.png',70,206,1140,380);
 text(s,'Same 27,148 cells at both depths. Five molecule draws per depth.',75,605,1140,48,28,true);
 text(s,'Technical resampling checks measurement depth. It does not add biological replicates.',75,665,1140,30,21);
 note(s,'Matched molecule depth',0,'All cells in the common compartment qualify at 500 and 1,000 UMIs. Each depth uses five exact molecule subsamples and the same midpoint cell-type weights. Both genes retain positive observed and fixed-mixture contrasts. NimB2 retains the larger mixture term and VLG-1 the larger within-type term in every draw.','UMI可近似理解为被检测到的RNA分子标记。抽稀仅重新抽原有细胞中的分子，不是重新取蚊子。两图纵轴是带+1的log2比例，不应把它当成未经正则化的倍数。');
}
{
 const s=slide('Q&A: why no time-effect p values?',{backup:true});
 text(s,'Day 2',180,230,320,48,35,true,orange,'center');text(s,'Day 7',780,230,320,48,35,true,teal,'center');
 tube(s,310,309,orange);tube(s,910,309,teal);
 text(s,'One pool\nSeven fat bodies pooled',120,410,440,95,30,false,blue,'center');
 text(s,'One pool\nSeven other fat bodies pooled',720,410,440,95,30,false,blue,'center');
 text(s,'Many cells describe each pool. Independent pools estimate variation between samples.',75,547,1140,88,31,true);
 text(s,'UMAP and effect accounting remain descriptive. Splitting cells cannot create mosquito replicates.',75,660,1140,42,21);
 note(s,'Biological replication and p values',0,'For fat body there is one pooled library at each day. Cells and molecule draws are not independent mosquito pools. Standard replicated time-effect DESeq2 analysis is therefore not supported. A cell-level p value would address a different and narrower question, and cannot establish a reproducible time effect.','缺少独立生物学重复，不是缺少伪重复。Pseudobulk按独立样本汇总已有细胞，不创造新样本。MA图可展示效应，volcano的显著性轴需要有效检验，不能把500/1000UMI抽样当生物重复。',
 'https://www.bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#can-i-use-deseq2-to-analyze-a-dataset-without-replicates ; Squair et al.2021 doi:10.1038/s41467-021-25960-2');
}
{
 const s=slide('Q&A: whole-transcriptome expression context',{backup:true});
 await image(s,'results/revision/expression_granulocyte_MA_slide.png',45,195,1190,430);
 text(s,'MA: mean abundance versus expression contrast. Colors show effect and technical criteria.',75,650,1140,48,23);
 note(s,'MA expression landscape',0,'This is supporting whole-transcriptome context within granulocytes. It uses summed-count CPM, unlike the mean per-cell CP10K decomposition in the main talk. The highlighted 229 day-two and 247 day-seven candidates are not significant DEGs.','CPM将同类细胞原始counts先汇总再按总counts缩放到百万；主讲分解使用每细胞CP10K再取均值，不能混用两种单位。MA横轴为两天CPM的算术平均值，用log刻度显示；纵轴为log2[(D7CPM+1)/(D2CPM+1)]。');
}
{
 const s=slide('Q&A: how the expression components add up',{backup:true});
 text(s,'Mean signal = Σ (cell-type proportion × mean RNA within that type)',75,190,1140,68,32,true);
 text(s,'Mixture term: Σ (p₇ − p₂) × (μ₇ + μ₂) / 2',75,275,1140,52,31,false,orange);
 text(s,'Within-type term: Σ (p₇ + p₂) × (μ₇ − μ₂) / 2',75,340,1140,52,31,false,teal);
 table(s,[['Gene','Total increase','Mixture','Within types'],...d.genes.map(g=>[g.label,g.observed_change.toFixed(2),g.mixture.toFixed(2),g.within.toFixed(2)])],80,426,1120,154,[280,280,280,280],27);
 text(s,'p = captured type proportion. μ = mean per-cell CP10K. The two terms sum to the observed change.',75,610,1140,58,25);
 note(s,'Exact accounting and normalization',0,'This is an exact symmetric accounting identity on linear relative-expression means. It is not a causal mediation model or an estimate of biological variance. Within-type change can include unmeasured substate mixtures. The reference proportions are the mean of day-two and day-seven proportions.','CP10K_gi=10000×count_gi/该细胞全部宿主基因UMI。每类型μ取线性CP10K均值；共同类型比例在共同区间内重新归一。ΣC+ΣW等于观察到的均值差。该算式不提供p值、不证明调控方向，也不表示绝对RNA分子数。');
}

await fs.writeFile(build+'/inspect.ndjson',(await p.inspect({kind:'slide,textbox,image,chart,table,notes',maxChars:260000})).ndjson);
for(const [i,s] of p.slides.items.entries())await fs.writeFile(`${build}/slide-${String(i+1).padStart(2,'0')}.png`,new Uint8Array(await(await p.export({slide:s,format:'png',scale:1})).arrayBuffer()));
const candidate=build+'/candidate-'+Date.now()+'.pptx';await(await PresentationFile.exportPptx(p)).save(candidate);
const result=await finalizePresentation({workspaceDir:ROOT,candidatePath:candidate,finalPath:ROOT+'/deliverables/Mosquito_Final_Presentation_Dec08_v3.pptx',pythonExecutable:process.env.ARTIFACT_PYTHON,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-heading-fit','--validate-bullet-geometry',...tableOwners.flatMap(n=>['--require-native-table-slide',String(n)])],explicitTotalSlideCount:12,requiredNativeChartOwnerSlides:chartOwners,requiredNativeTableOwnerSlides:tableOwners,materializeLiteralChartWorkbooks:true,fontPolicy:{basis:'reference',families:['Calibri','Aptos'],referencePath:SOURCE,referenceSha256:crypto.createHash('sha256').update(await fs.readFile(SOURCE)).digest('hex')},verifyArtifactToolImport:true,receiptPath:build+'/validation-'+Date.now()+'.json'});
const timing={presentation_date:'2026-12-08',main_content_slides:6,visible_slides:8,hidden_backup_slides:4,talk_limit_seconds:360,allocated_seconds:notes.filter(n=>!n.backup).reduce((a,b)=>a+b.seconds,0),qa_seconds:240,slides:notes};
await fs.writeFile(ROOT+'/provenance/presentation_v3_timing_and_script.json',JSON.stringify(timing,null,2)+'\n');
await fs.writeFile(ROOT+'/deliverables/Presentation_Notes_6min_Dec08_v3.txt',notes.map(n=>`Slide ${n.slide} — ${n.title}${n.backup?' (hidden Q&A)':` (${n.seconds} seconds)`}\n${n.english}\n\n${n.chinese}\n`).join('\n'));
console.log(JSON.stringify({final:result.finalPath,visible:8,total:12,seconds:timing.allocated_seconds}));
