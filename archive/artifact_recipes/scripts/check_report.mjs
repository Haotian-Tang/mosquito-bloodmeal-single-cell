import {createRequire} from 'node:module';
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';
const root=path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const dep=process.env.WORKSPACE_NODE_MODULES;
if(!dep) throw new Error('Set WORKSPACE_NODE_MODULES to the bundled Node package directory.');
const require=createRequire(path.join(dep,'__resolver.cjs'));
const {chromium}=require('playwright');
const browser=await chromium.launch({executablePath:process.env.CHROME_PATH||'/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',headless:true});
const page=await browser.newPage({viewport:{width:1360,height:1000},deviceScaleFactor:1});
const errors=[];page.on('pageerror',e=>errors.push(e.message));
await page.goto('file://'+root+'/REPORT.html',{waitUntil:'load'});
await page.screenshot({path:root+'/results/report_preview_top.png'});
const extensionHeading=page.getByRole('heading',{name:'New exploration: captured composition versus within-type expression',exact:true});
if(await extensionHeading.count()){
  await extensionHeading.evaluate(e=>e.scrollIntoView({block:'start'}));
  await page.waitForTimeout(400);
  await page.screenshot({path:root+'/results/report_preview_extension.png'});
}
const count=await page.locator('#gene option').count();
if(count<1)throw new Error('No gene options.');
await page.selectOption('#tissue','fatbody');
const fatbodyOptions=await page.locator('#gene option').count();
if(fatbodyOptions<1)throw new Error('No fatbody gene options.');
const cellTypes=await page.locator('#celltype option').evaluateAll(a=>a.map(x=>x.value));
await page.selectOption('#celltype',cellTypes[cellTypes.length-1]);
const genes=await page.locator('#gene option').evaluateAll(a=>a.map(x=>x.value));
await page.selectOption('#gene',genes[genes.length-1]);
const circles=await page.locator('#genechart circle').count();
if(circles!==2)throw new Error('Expected two observed timepoint circles.');
await page.locator('#genechart').scrollIntoViewIfNeeded();
await page.screenshot({path:root+'/results/report_preview_explorer.png'});
if(errors.length)throw new Error(errors.join('\n'));
const out={status:'PASS',browser:'headless Chromium',gene_options_initial:count,fatbody_gene_options:fatbodyOptions,
    report_sha256:createHash('sha256').update(await fs.readFile(root+'/REPORT.html')).digest('hex'),
    timepoint_circles:circles,js_errors:errors,checks:['report loads offline','initial data populated','tissue selection','cell type selection','gene selection','two observed timepoints']};
await fs.writeFile(root+'/results/browser_validation.json',JSON.stringify(out,null,2));
console.log(out);await browser.close();
