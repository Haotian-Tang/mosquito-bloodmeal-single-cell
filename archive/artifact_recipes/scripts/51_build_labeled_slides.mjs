/* Direct cell-class labels and verified day-region labels on the saved atlas. */
import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {PresentationFile,FileBlob} from '@oai/artifact-tool';

const ROOT=process.env.MOSQUITO_PROJECT_ROOT??path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const SKILL=process.env.PRESENTATION_SKILL_DIR;
if(!SKILL||!process.env.ARTIFACT_PYTHON)throw new Error('Set the bundled artifact runtime environment.');
const {applyPresentationChartFont,finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const SOURCE=ROOT+'/deliverables/Mosquito_Final_Presentation_Dec08_v7.pptx';
const build=ROOT+'/.build/story_v8';await fs.mkdir(build,{recursive:true});
const d=JSON.parse(await fs.readFile(ROOT+'/provenance/story_v3_data.json','utf8'));
const ev=JSON.parse(await fs.readFile(ROOT+'/provenance/evidence_v5_data.json','utf8'));
const digest=JSON.parse(await fs.readFile(ROOT+'/provenance/digestion_v6_data.json','utf8'));
const atlas=JSON.parse(await fs.readFile(ROOT+'/provenance/atlas_v7_data.json','utf8'));
const p=await PresentationFile.importPptx(await FileBlob.load(SOURCE));
const cover=p.slides.items[0].copy(),body=p.slides.items[8].copy();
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
function chart(s,config,type='bar'){
 // The editable Excel snapshot supports 15 significant digits. Keep scientific
 // precision in story_v3_data.json and round only chart caches to six decimals.
 const cfg=structuredClone(config);cfg.series=cfg.series.map(g=>({...g,values:g.values.map(v=>Number(v.toFixed(6)))}));
 const c=s.charts.add(type,cfg);applyPresentationChartFont(c,{fontFamily:'Calibri'});chartOwners.push(p.slides.items.length);return c;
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
 text(s,'Haotian Tang',110,470,1080,43,28,false,white);
 text(s,'8 December 2026',110,528,1080,45,27,false,white);
 note(s,'Interpreting immune RNA after a mosquito bloodmeal',12,
 'I asked why an immune-associated RNA signal changes after a mosquito bloodmeal. Does the sample contain a different mix of cells, or do similar cells express more RNA?',
 '主线：吸血后两个时间点的免疫相关 RNA 差异，来自捕获细胞构成，还是同类细胞内部的相对表达变化？本项目是公开数据再分析。');
}
// Background and experimental design in one original scientific schematic.
{
 const s=slide('Experimental design');
 await image(s,'assets/feedback_v7/large_cup_three_feeding_2x.png',25,243,250,214);
 text(s,'Rabbit red-cell\nmeal',25,465,270,64,24,true,blue,'center');
 text(s,'Membrane feeding',25,536,270,38,23,false,blue,'center');
 line(s,285,365,325,365,gray,2.5,true);
 line(s,325,295,325,460,gray,2);
 line(s,325,295,355,295,gray,2,true);line(s,325,460,355,460,gray,2,true);
 text(s,'Day 2',370,232,160,38,28,true,orange,'center');
 text(s,'Day 7',370,407,160,38,28,true,teal,'center');
 await image(s,'assets/feedback_v7/pool_7_females_2x.png',365,260,170,105);
 await image(s,'assets/feedback_v7/pool_7_females_2x.png',365,435,170,105);
 text(s,'7 females',370,366,160,38,27,true,blue,'center');
 text(s,'7 females',370,541,160,38,27,true,blue,'center');
 line(s,535,320,590,320,gray,2.5,true);line(s,535,495,590,495,gray,2.5,true);
 text(s,'Midgut',590,232,170,38,27,true,orange,'center');
 text(s,'Fat body',760,232,190,38,27,true,teal,'center');
 tube(s,650,283,orange);tube(s,831,283,teal);
 tube(s,650,458,orange);tube(s,831,458,teal);
 text(s,'7,512 cells',590,371,170,36,26,true,blue,'center');
 text(s,'13,400 cells',765,371,180,36,26,true,blue,'center');
 text(s,'6,935 cells',590,546,170,36,26,true,blue,'center');
 text(s,'14,326 cells',765,546,180,36,26,true,blue,'center');
 // A bracket groups four separate libraries under the shared workflow.
 // Avoid a converging flow that could imply physically mixing the four pools.
 line(s,935,281,958,281,gray,2);line(s,958,281,958,550,gray,2);line(s,935,550,958,550,gray,2);
 line(s,958,415,1004,415,gray,2,true);
 text(s,'4 separate libraries',994,232,230,42,24,true,blue,'center');
 for(let j=0;j<9;j++)shape(s,'ellipse',1030+(j%3)*35,275+Math.floor(j/3)*35,23,23,j%2?teal:orange);
 text(s,'10x scRNA-seq',1002,431,220,44,28,true,blue,'center');
 text(s,'42,173 cells\nafter QC',1000,490,225,75,26,false,blue,'center');
 shape(s,'rect',65,598,1150,2,'#D9E2E8');
 text(s,'Midgut: blood digestion and local defense',70,614,585,40,25,false,orange);
 text(s,'Fat body: metabolism and systemic defense',650,614,575,40,25,false,teal);
 text(s,'Same seven females supply both tissues each day. One pool per tissue and day. No unfed control.',70,664,1140,30,20);
 note(s,'Experimental design',45,
 'The source study fed female mosquitoes a rabbit red-cell meal through an artificial membrane. At days two and seven, seven females supplied paired midgut and fat-body preparations, pooled separately. This produced four libraries and forty-two thousand retained cells. The midgut digests blood and supports local defense. The fat body handles nutrients and systemic defense. I focus on its immune-cell mixture. Both days follow feeding, and there is just one pool per tissue and day.',
 '人工膜饲喂兔红细胞配制血餐。每个时间点示意图画出恰好7只雌蚊，每只提供配对中肠与腹部脂肪体，按组织分别混池。饲喂器上的蚊子只说明喂食过程，不是额外计入采样的个体。四个独立文库统一进入相同scRNA流程；右侧括号不表示将四个池混到一起。图中4个数字都是完整图谱QC后细胞数：中肠D2/D7为7512/6935，脂肪体13400/14326，共42173。第4页UMAP使用全部脂肪体细胞，右侧比例和后续分解仍使用11类共同细胞。D2为消化接近完成、卵黄生成下降阶段，D7为较晚组织稳态阶段；没有未吸血对照，也没有产卵条件。腹部脂肪体制备含附着组织。',
 'Vial et al.2025 https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/ Results and STAR Methods: washed rabbit erythrocytes with supplemented L-15, Hemotek at37C,15min. Seven paired midguts/fat bodies per day. Original vector illustrations in assets/feedback_v7. The top-membrane cup is a generic membrane-feeding schematic, not an exact drawing of the study hardware.');
}
// Explain the question before showing any result.
{
 const s=slide('Research question');
 text(s,'Do RNA changes from day 2 to day 7 reflect cell proportions\nor expression within cell types?',75,173,1135,80,30);
 text(s,'Cell mix?',75,289,525,46,34,true,orange,'center');
 text(s,'RNA per cell?',685,289,530,46,34,true,teal,'center');
 text(s,'Day 2',93,343,180,35,25,false,blue,'center');text(s,'Day 7',367,343,180,35,25,false,blue,'center');
 text(s,'Day 2',703,343,180,35,25,false,blue,'center');text(s,'Day 7',977,343,180,35,25,false,blue,'center');
 cellGroup(s,95,390,2,3);cellGroup(s,369,390,4,3);line(s,290,438,344,438,gray,2,true);
 cellGroup(s,705,390,2,3);cellGroup(s,979,390,2,7);line(s,900,438,954,438,gray,2,true);
 note(s,'Research question',30,
 'Do changes between days two and seven reflect different captured cell proportions, or different expression within types? I compare immune-associated fat-body examples with a digestive midgut example. Expression is relative: I normalize every cell to ten thousand captured molecules, called CP10K.',
 '这页直接解释more mRNA or more cells。左边：表达该基因的类型比例增加，即使每个细胞不变，总体均值也会上升。右边：构成不变，同类细胞内部相对表达上升。固定细胞构成后的比较用两天比例的平均值作共同权重。CP10K是每细胞宿主UMI总数缩放到1万，避免把更深测序当更高相对表达。这不是绝对mRNA测量。图中细胞和RNA点是解释性示意，不是实际计数。');
}
// Result1 links the single-cell map to the composition question.
{
 const s=slide('Captured cell composition');
 await image(s,'results/evidence_v8/fatbody_labeled_by_day.png',45,180,770,460);
 chart(s,{position:pos(850,215,340,350),categories:['Day 2','Day 7'],series:[{name:'Captured granulocytes',values:[d.day2.granulocyte_percent,d.day7.granulocyte_percent],fill:atlas.groups.find(g=>g.display_group==='Granulocytes').display_color}],
  hasLegend:false,barOptions:{direction:'column',grouping:'clustered',gapWidth:150},
  dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.0"%"',textStyle:{fontSize:25,fill:blue,bold:true}},
  xAxis:{textStyle:{fontSize:24,fill:blue}},yAxis:{min:0,max:25,majorUnit:5,title:{text:'Granulocytes (%)',textStyle:{fontSize:21,fill:blue}},numberFormatCode:'0',textStyle:{fontSize:21,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 text(s,'D2: 1,129 / 13,233\nD7: 2,554 / 13,915',865,587,330,64,22);
 text(s,'UMAP: all 27,726 fat-body cells. Bar: eleven shared types. Day and library effects cannot be separated.',75,668,1140,28,20);
 note(s,'Captured cell composition',35,
 'The left region is almost entirely day seven; the right region is day two. Cell names identify the authors\' reference classes, with granulocytes highlighted. Each day used a separate pooled library, so time and library effects cannot be separated. The fraction bar still compares eleven shared types and shows eight point five versus eighteen point four percent.',
 '已逐细胞核对时间：在UMAP1最大中间空隙3.0021到6.3394的中点4.6707划分，左侧为14326个Day7细胞加1个Day2的Oenocyte（99.993%为D7），右侧13399个细胞均为D2。所以标签保持左Day7、右Day2，不翻转坐标，也不声称左侧绝对无例外。全部27726细胞原样保留。细胞类别名直接标在代表性区域旁，同一类可有多个分散区域；这是9个展示类别对16个作者标签的可视合并，不是新聚类。粒细胞两个主要区域加粗标注并突出显示。日期与文库完全重合，不能把左右分离当作时间因果、分化轨迹或细胞移动。右侧比例仍是11类共同范围1129/13233和2554/13915，NimB2/VLG1分解不变。',
 'Existing saved X_umap and per-cell day labels in results/evidence_v7/fatbody_all_cells_umap.csv.gz; scripts/50_prepare_labeled_atlas.py; provenance/atlas_v8_label_audit.json; fixed eleven-type proportions in provenance/story_v3_data.json.');
}
// New evidence1: measured RNA within reference types, before accounting.
{
 const s=slide('Expression within cell types');
 for(const [j,g] of ev.genes.entries()){
  const profiles=[...g.profiles].reverse();
  chart(s,{position:pos(j===0?45:650,209,555,386),title:j===0?'NimB2: hemocyte marker':'VLG-1: stress and virus interactions',
   titleTextStyle:{fontSize:25,fill:blue},categories:profiles.map(q=>q.label),series:[
    {name:'Day 2',values:profiles.map(q=>q.mean_day2),fill:'#8C9CA9'},
    {name:'Day 7',values:profiles.map(q=>q.mean_day7),fill:blue}],
   hasLegend:false,barOptions:{direction:'bar',grouping:'clustered',gapWidth:90},
   dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:21,fill:blue}},
   xAxis:{textStyle:{fontSize:23,fill:blue}},
   yAxis:{min:0,max:j===0?45:15,majorUnit:j===0?10:5,
     title:{text:'Mean relative RNA (CP10K)',textStyle:{fontSize:23,fill:blue}},
     numberFormatCode:'0',textStyle:{fontSize:22,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 }
 shape(s,'rect',400,616,17,17,'#8C9CA9');text(s,'Day 2',429,604,145,40,25);
 shape(s,'rect',640,616,17,17,blue);text(s,'Day 7',669,604,145,40,25);
 text(s,'Three selected types shown. All eleven types enter the accounting. Gene panels use different scales.',75,667,1140,30,20);
 note(s,'Expression within cell types',40,
 'NimB2 is a marker used to identify hemocytes, the insect immune blood cells. VLG-one is a Vago-like gene linked to stress and virus interactions. Its mechanism is unresolved, so I do not call it an antiviral activator. Here, NimB2 is concentrated in granulocytes. VLG-one rises in granulocytes and in nutrient-associated trophocytes. I show three types, while the calculation retains eleven.',
 '这张补上实际表达的中间证据。NimB2在粒细胞26.45到36.86，TP1为0.19到0.85，TP2为0.23到0.44；VLG1相应为1.63到4.13、2.00到5.15、3.66到12.31。均值包括未检出细胞的零值，使用线性CP10K，不是log后均值。这里只展示免疫粒细胞和两个主要营养型细胞参考群，计算保留全部11类，完整数据在results/evidence_v5/all_11_type_accounting.csv。左右基因轴范围不同，不能通过横向条长直接比较两个基因的绝对大小。',
 'Frozen results/tables/extension_cell_type_contributions.csv.gz; scripts/41_prepare_expression_evidence.py; provenance/evidence_v5_data.json. Gene functions: Vial et al.2025 https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/; Couderc et al.2025 https://pmc.ncbi.nlm.nih.gov/articles/PMC12302559/ doi:10.1186/s12915-025-02325-5. NimB2 is used as a marker; VLG-1 is not an established antiviral activator.');
}
// New evidence2: direct observed and same-mixture means explain W before C/W.
{
 const s=slide('NimB2: fixing the cell mix');
 const g=ev.genes[0];
 text(s,'Each cell type uses its average proportion across the two days.',70,173,1140,48,28);
 chart(s,{position:pos(65,238,760,365),categories:['Actual mix','Same mix'],series:[
   {name:'Day 2',values:[g.observed_day2,g.fixed_day2],fill:'#8C9CA9'},
   {name:'Day 7',values:[g.observed_day7,g.fixed_day7],fill:blue}],
  hasLegend:true,legend:{position:'bottom',textStyle:{fontSize:24,fill:blue}},
  barOptions:{direction:'column',grouping:'clustered',gapWidth:100},
  dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:25,fill:blue,bold:true}},
  xAxis:{textStyle:{fontSize:27,fill:blue}},
  yAxis:{min:0,max:9,majorUnit:2,title:{text:'Mean relative RNA (CP10K)',textStyle:{fontSize:23,fill:blue}},numberFormatCode:'0',textStyle:{fontSize:23,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 text(s,'Within-type change',875,273,335,43,29,true,teal);
 text(s,'5.58 − 3.80 = 1.78',875,324,335,70,31,false,teal);
 text(s,'Cell-mixture change',875,433,335,43,29,true,orange);
 text(s,'4.87 − 1.78 = 3.09',875,484,335,70,31,false,orange);
 text(s,'Same mix means the same type weights on both days. Actual increase: 7.35 − 2.48 = 4.87.',75,659,1140,45,23);
 note(s,'Actual versus same-mixture means',50,
 'This page uses NimB2 alone to show the calculation. Each cell type receives its average proportion across the two days. The actual mean rises from two point four eight to seven point three five. With the same mix, it rises from three point eight zero to five point five eight. The remaining one point seven eight is the within-type term. Subtracting it from the actual increase gives the three point zero nine mixture term. We reweight averages, not measured RNA counts.',
 '这一页直接说明1.78从哪里来。每类共同权重pbar=(p2+p7)/2，粒细胞为13.443%，其他十类也各用自己的平均比例，并非每类1/11。NimB2实际均值2.478852到7.345383；固定构成均值3.800940到5.579175，差1.778235。D2粒细胞权重从8.53%提高到13.44%，因此基线均值上移；D7从18.35%降到13.44%，因此终点均值下移。VLG1固定构成差3.773187。两组柱分别比较实际构成与共同构成下的D2/D7，不是连续轨迹。',
 'Frozen expression accounting; provenance/evidence_v5_data.json; results/evidence_v5/all_11_type_accounting.csv.');
}
// Result2 directly answers the research question with two audited genes.
{
 const s=slide('Sources of RNA change');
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
 note(s,'Sources of RNA change',40,
 'The remaining same-mix increase is the within-type term, shown in teal. Subtract it from the actual increase to obtain the mixture term, shown in orange. For NimB2, four point eight seven minus one point seven eight gives three point zero nine. For VLG-one, the net mixture term is zero point six one, while three point seven seven remains within types. Matching molecule depth preserves this distinction. These are descriptive accounting terms, not causal effects.',
 '本页是主结果：比较两个总体增加相近的免疫相关基因。NimB2总变化约+4.87=构成项+3.09与类型内项+1.78；VLG1约+4.38=+0.61与+3.77。单位均为线性平均每细胞CP10K。这个对称中点算术恒等式不提供因果解释或显著性。NimB2不独属于粒细胞，不能把构成项全部归给粒细胞增加。类型内项也可能包含未拆分状态及文库差异。全部27148个细胞均符合500和1000UMI匹配条件，每深度5次抽样，两基因均保持正方向及C/W大小关系。');
}
// A digestive comparator answers the same question in the other sampled organ.
{
 const s=slide('Digestion: midgut Lipase 1');
 text(s,'Lipase 1 encodes an enzyme involved in lipid breakdown.',70,173,1140,48,28);
 chart(s,{position:pos(65,238,760,365),categories:['Actual mix','Same mix'],series:[
   {name:'Day 2',values:[digest.observed_day2,digest.fixed_day2],fill:'#8C9CA9'},
   {name:'Day 7',values:[digest.observed_day7,digest.fixed_day7],fill:blue}],
  hasLegend:true,legend:{position:'bottom',textStyle:{fontSize:24,fill:blue}},
  barOptions:{direction:'column',grouping:'clustered',gapWidth:100},
  dataLabels:{showValue:true,position:'outEnd',numberFormatCode:'0.00',textStyle:{fontSize:25,fill:blue,bold:true}},
  xAxis:{textStyle:{fontSize:27,fill:blue}},yAxis:{min:0,max:14,majorUnit:4,title:{text:'Mean CP10K',textStyle:{fontSize:23,fill:blue}},numberFormatCode:'0',textStyle:{fontSize:23,fill:blue},majorGridlines:{fill:'#DFE7EC',width:1}}});
 text(s,'Total change',890,252,310,40,28,true);
 text(s,'−11.37 CP10K',890,295,310,55,32);
 text(s,'Within types: −11.14',890,395,310,60,30,true,teal);
 text(s,'Cell mixture: −0.23',890,475,310,60,30,true,orange);
 text(s,'Six shared midgut types: 6,876 cells on day 2 and 6,497 on day 7.',75,655,1140,45,23);
 note(s,'Digestive comparator: Lipase 1',40,
 'The same question also matters for digestion. Lipase one encodes a lipid-breakdown enzyme. Its midgut RNA mean falls from eleven point three eight to about zero point zero one. Fixing the cell mix leaves almost the same decline. Of the eleven point three seven unit decrease, eleven point one four belongs to the within-type term. This is consistent with the later post-digestion stage. We measured RNA, not enzyme activity.',
 '这页补上消化例子。Lipase1 AAEL012340的来源注释是lipase1 precursor，参与脂质分解。共同中肠范围为6类、D2为6876细胞、D7为6497。观察均值11.381952到0.011433，固定构成11.155154到0.011758；总差−11.370519=构成−0.227124+类型内−11.143396。不是脂肪体的数据或11类分母。该方向在所有500/1000UMI抽样保留，但中肠深度筛选改变D2子集，且微小构成项可变号，不能沿用脂肪体同一27148细胞的说法。RNA下降不等于已直接测到酶活性下降，亦不证明时间因果。',
 'Vial et al.2025; source annotation and results/tables/midgut_prior_gene_decomposition.csv; scripts/44_prepare_digestive_evidence.py; provenance/digestion_v6_data.json.');
}
// Concrete conclusions, with the measurement limit and next experiment.
{
 const s=slide('Conclusion');
 text(s,'Cell mixture and expression both matter.',75,199,1135,65,36,true);
 shape(s,'ellipse',75,298,44,44,orange);text(s,'1',75,300,44,38,28,true,white,'center');
 text(s,'NimB2: a larger cell-mixture component',145,292,1050,65,32);
 shape(s,'ellipse',75,394,44,44,teal);text(s,'2',75,396,44,38,28,true,white,'center');
 text(s,'VLG-1: a larger within-type expression component',145,388,1050,65,32);
 shape(s,'ellipse',75,490,44,44,blue);text(s,'3',75,492,44,38,28,true,white,'center');
 text(s,'Lipase 1: decline mainly within midgut cell types',145,484,1050,65,32);
 text(s,'Next: independent pools, direct cell counts and functional assays.',75,591,1135,52,27,true);
 text(s,'Relative RNA and captured proportions. One pool per day cannot establish a reproducible time effect.',75,655,1140,45,21);
 note(s,'Conclusion',45,
 'The observed post-bloodmeal RNA changes have different components. NimB2 has a larger cell-mixture term, whereas most of the VLG-one increase remains within cell types. In the midgut, the digestive Lipase-one decline also remains mainly within types. Our added analysis quantifies these distinctions beyond recovering the atlas. Independent pools, direct cell counts and functional measurements are needed before inferring reproducible immune or digestive activity changes.',
 '结论覆盖已展示的脂肪体与中肠例子：NimB2较大的构成项、VLG1较大的类型内上升、Lipase1主要保留的类型内下降。对VLG1只陈述数据和已知应激/病毒相关背景，不据此称免疫增强。Lipase1 RNA变化不等于已测酶活性。新增工作是量化不同来源，而非首次发现新细胞亚群。');
}
{
 const s=slide('References');
 text(s,'Vial et al. (2025). Single-cell transcriptional landscapes of Aedes aegypti midgut and fat body after a bloodmeal. Cell Genomics 5, 100924.\nhttps://doi.org/10.1016/j.xgen.2025.100924    Data: GEO GSE281673',75,195,1120,120,25);
 text(s,'Couderc et al. (2025). Aedes aegypti VLG-1 challenges the assumed antiviral nature of Vago genes. BMC Biology 23, 223.\nhttps://doi.org/10.1186/s12915-025-02325-5',75,330,1120,107,25);
 text(s,'Wolf et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. Genome Biology 19, 15.\nhttps://doi.org/10.1186/s13059-017-1382-0',75,452,1120,100,25);
 text(s,'Squair et al. (2021). Confronting false discoveries in single-cell differential expression. Nature Communications 12, 5692.\nhttps://doi.org/10.1038/s41467-021-25960-2',75,572,1120,107,25);
 note(s,'References',2,'These are the study, data and analysis-method references.','文献页只短暂停留，不逐条朗读。');
}
{
 const s=slide('',{isCover:true});text(s,'Thank you',110,250,1080,110,76,false,gold);text(s,'Questions?',110,390,1080,65,36,false,white);
 note(s,'Thank you',3,'Thank you. I am happy to take questions.','停留此页，进入4分钟Q&A。后面四页隐藏备份。');
}
// Hidden, focused Q&A support, rather than more main-talk results.
{
 const s=slide('Q&A: matched RNA depth',{backup:true});
 await image(s,'results/story_v3/two_gene_depth_check.png',70,206,1140,380);
 text(s,'Same 27,148 cells at both depths. Five molecule draws per depth.',75,605,1140,48,28,true);
 text(s,'Technical resampling checks measurement depth. It does not add biological replicates.',75,665,1140,30,21);
 note(s,'Matched molecule depth',0,'All cells in the common compartment qualify at 500 and 1,000 UMIs. Each depth uses five exact molecule subsamples and the same midpoint cell-type weights. Both genes retain positive observed and fixed-mixture contrasts. NimB2 retains the larger mixture term and VLG-1 the larger within-type term in every draw.','UMI可近似理解为被检测到的RNA分子标记。抽稀仅重新抽原有细胞中的分子，不是重新取蚊子。两图纵轴是带+1的log2比例，不应把它当成未经正则化的倍数。');
}
{
 const s=slide('Q&A: biological replication',{backup:true});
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
 const s=slide('Q&A: MA plot',{backup:true});
 await image(s,'results/revision/expression_granulocyte_MA_slide.png',45,195,1190,430);
 text(s,'MA: mean abundance versus expression contrast. Colors show effect and technical criteria.',75,650,1140,48,23);
 note(s,'MA expression landscape',0,'This is supporting whole-transcriptome context within granulocytes. It uses summed-count CPM, unlike the mean per-cell CP10K decomposition in the main talk. The highlighted 229 day-two and 247 day-seven candidates are not significant DEGs.','CPM将同类细胞原始counts先汇总再按总counts缩放到百万；主讲分解使用每细胞CP10K再取均值，不能混用两种单位。MA横轴为两天CPM的算术平均值，用log刻度显示；纵轴为log2[(D7CPM+1)/(D2CPM+1)]。');
}
{
 const s=slide('Q&A: expression components',{backup:true});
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
const result=await finalizePresentation({workspaceDir:ROOT,candidatePath:candidate,finalPath:ROOT+'/deliverables/Mosquito_Final_Presentation_Dec08_v8.pptx',pythonExecutable:process.env.ARTIFACT_PYTHON,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-heading-fit','--validate-bullet-geometry',...tableOwners.flatMap(n=>['--require-native-table-slide',String(n)])],explicitTotalSlideCount:15,requiredNativeChartOwnerSlides:[...new Set(chartOwners)],requiredNativeTableOwnerSlides:tableOwners,materializeLiteralChartWorkbooks:true,fontPolicy:{basis:'reference',families:['Calibri','Aptos'],referencePath:SOURCE,referenceSha256:crypto.createHash('sha256').update(await fs.readFile(SOURCE)).digest('hex')},verifyArtifactToolImport:true,receiptPath:build+'/validation-'+Date.now()+'.json'});
const timing={presentation_date:'2026-12-08',main_content_slides:9,visible_slides:11,hidden_backup_slides:4,talk_limit_seconds:360,allocated_seconds:notes.filter(n=>!n.backup).reduce((a,b)=>a+b.seconds,0),qa_seconds:240,slides:notes};
await fs.writeFile(ROOT+'/provenance/presentation_v8_timing_and_script.json',JSON.stringify(timing,null,2)+'\n');
await fs.writeFile(ROOT+'/deliverables/Presentation_Notes_6min_Dec08_v8.txt',notes.map(n=>`Slide ${n.slide} — ${n.title}${n.backup?' (hidden Q&A)':` (${n.seconds} seconds)`}\n${n.english}\n\n${n.chinese}\n`).join('\n'));
console.log(JSON.stringify({final:result.finalPath,visible:11,total:15,seconds:timing.allocated_seconds}));
