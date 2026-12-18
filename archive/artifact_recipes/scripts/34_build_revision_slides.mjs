/* Optional PowerPoint authoring recipe. Scientific analysis is independent. */
import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {PresentationFile,FileBlob} from '@oai/artifact-tool';
const ROOT=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const SKILL=process.env.PRESENTATION_SKILL_DIR;
if(!SKILL||!process.env.ARTIFACT_PYTHON)throw new Error('Set artifact runtime environment variables.');
const {makeNativeBulletParagraphs,applyPresentationChartFont,finalizePresentation}=await import(pathToFileURL(path.join(SKILL,'container_tools/artifact_tool_utils.mjs')).href);
const content=JSON.parse(await fs.readFile(path.join(ROOT,'provenance/revision_presentation_content.json'),'utf8'));
const ref=path.join(ROOT,'provenance/Mosquito_Midterm_Design_Template.pptx');
const p=await PresentationFile.importPptx(await FileBlob.load(ref));
const cover=p.slides.items[0].copy(),body=p.slides.items[1].copy();
for(const s of [...p.slides.items])s.delete();
const blue='#164678',grey='#79849C';
const pos=(left,top,width,height)=>({left,top,width,height});
function text(s,o){
 const t=s.shapes.add({geometry:'textbox',position:pos(o.x,o.y,o.w,o.h),fill:'none',line:{fill:'none',width:0}});
 t.text=o.text;t.text.style={typeface:'Calibri',fontSize:o.size??29,bold:o.bold??false,color:o.color??blue,autoFit:'none'};t.text.insets=0;
 if(o.bullets)t.text=makeNativeBulletParagraphs(o.bullets,{marginLeftPoints:20,hangingPoints:10,spaceAfterPoints:o.space??20});
 return t;
}
function table(s,o){
 const t=s.tables.add({rows:o.values.length,columns:o.values[0].length,left:o.x,top:o.y,width:o.w,height:o.h,columnWidths:o.widths,values:o.values});
 t.borders.assign({style:'solid',fill:'#B6B6B6',width:.65});
 for(let r=0;r<o.values.length;r++){
  t.rows[r].height=o.h/o.values.length;
  for(let c=0;c<o.values[r].length;c++){
   const cell=t.getCell(r,c);cell.text.style={typeface:'Calibri',fontSize:o.size??26,color:o.cellTextColors?.[r]?.[c]??blue,bold:r===0};cell.fill=o.cellFills?.[r]?.[c]??(r===0?'#F0E6CE':'#FFFFFF');
  }
 }
}
function chart(s,o){
 const cfg=structuredClone(o.config);
 cfg.series=cfg.series.map(a=>({...a,values:a.values.map(v=>Number(Number(v).toFixed(6)))}));
 for(const axis of ['xAxis','yAxis'])if(typeof cfg[axis]?.title==='string')cfg[axis].title={text:cfg[axis].title,textStyle:{fontSize:24,fill:blue}};
 const c=s.charts.add(o.type??'bar',cfg);applyPresentationChartFont(c,{fontFamily:'Calibri'});
}
const timed=[];const tables=[],charts=[];
for(const [i,c] of content.slides.entries()){
 const s=p.slides.addCopy(c.cover?cover:body);s.hidden=Boolean(c.backup);
 for(const o of [...s.shapes.items]){
  if(!c.cover&&['footer','slideNumber'].includes(o.placeholderType)){
   o.text=o.placeholderType==='footer'?'Mosquito final project':String(i+1);
   o.text.style={typeface:'Calibri',fontSize:13.33,color:grey,alignment:o.placeholderType==='footer'?'right':'left'};
  }else o.delete();
 }
 for(const o of [...s.images.items])o.delete();
 if(!c.cover)text(s,{text:c.title,x:60,y:87,w:1160,h:84,size:c.title.length>56?46:49});
 for(const o of c.figures??[]){
  const blob=await fs.readFile(path.join(ROOT,o.path));
  s.images.add({blob,contentType:'image/png',alt:o.alt??path.basename(o.path),fit:'contain',position:pos(o.x,o.y,o.w,o.h)});
 }
 for(const o of c.texts??[])text(s,o);
 for(const o of c.tables??[]){table(s,o);tables.push(i+1);}
 for(const o of c.charts??[]){chart(s,o);charts.push(i+1);}
 s.speakerNotes.text=(c.backup?'Q&A BACKUP':'MAIN TALK '+c.seconds+' seconds')+'\n\n'+(c.english??'')+'\n\n中文说明\n'+(c.chinese??'')+'\n\nSources\n'+(c.sources??content.default_sources);
 if(!c.backup)timed.push({slide:i+1,title:c.title??content.title,seconds:c.seconds,english:c.english,chinese:c.chinese});
}
const build=path.join(ROOT,'.build/revision/slides');await fs.mkdir(build,{recursive:true});
await fs.writeFile(path.join(ROOT,'provenance/revision_presentation_timing_and_script.json'),JSON.stringify({presentation_date:'2026-12-08',main_slides:timed.length,backup_slides:content.slides.length-timed.length,allocated_seconds:timed.reduce((a,b)=>a+b.seconds,0),talk_limit_seconds:360,qa_seconds:240,slides:timed},null,2));
await fs.writeFile(path.join(build,'deck_inspect.ndjson'),(await p.inspect({kind:'slide,textbox,image,table,chart,notes',maxChars:220000})).ndjson);
for(const [i,s] of p.slides.items.entries())await fs.writeFile(path.join(build,`slide-${String(i+1).padStart(2,'0')}.png`),new Uint8Array(await(await p.export({slide:s,format:'png',scale:1})).arrayBuffer()));
const candidate=path.join(build,'candidate-'+Date.now()+'.pptx');await(await PresentationFile.exportPptx(p)).save(candidate);
const output=process.env.REVISION_PPTX_NAME??'Mosquito_Final_Presentation_Dec08.pptx';
const uniqueTables=[...new Set(tables)],uniqueCharts=[...new Set(charts)];
const result=await finalizePresentation({workspaceDir:ROOT,candidatePath:candidate,finalPath:path.join(ROOT,'deliverables',output),pythonExecutable:process.env.ARTIFACT_PYTHON,integrityValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_package_integrity.py'),layoutValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_layout_geometry.py'),layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-heading-fit','--validate-bullet-geometry',...uniqueTables.flatMap(n=>['--require-native-table-slide',String(n)])],explicitTotalSlideCount:content.slides.length,requiredNativeTableOwnerSlides:uniqueTables,requiredNativeChartOwnerSlides:uniqueCharts,materializeLiteralChartWorkbooks:true,fontPolicy:{basis:'reference',families:['Calibri','Aptos'],referencePath:ref,referenceSha256:crypto.createHash('sha256').update(await fs.readFile(ref)).digest('hex')},verifyArtifactToolImport:true,receiptPath:path.join(build,'validation-'+Date.now()+'.json')});
console.log(JSON.stringify({final:result.finalPath,total:content.slides.length,main:timed.length,seconds:timed.reduce((a,b)=>a+b.seconds,0)}));
