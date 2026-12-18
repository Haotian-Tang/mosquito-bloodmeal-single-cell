// Optional asset rendering only: requires the sharp Node.js package.
const fs = require('node:fs/promises');
const path = require('node:path');
const sharp = require('sharp');
const root = __dirname;
const names = ['mosquito', 'membrane_feeder', 'abdomen_tissues'];
(async () => {
  for (const name of names) {
    const svg = path.join(root, `${name}.svg`);
    await sharp(svg).resize({width:350}).png().toFile(path.join(root, `${name}.png`));
    await sharp(svg).resize({width:700}).png().toFile(path.join(root, `${name}_2x.png`));
  }
  const labels = ['Mosquito', 'Membrane feeding', 'Abdominal tissues'];
  const labelSvg = Buffer.from(`<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="400"><g fill="#164678" font-family="Arial, sans-serif" font-size="23" text-anchor="middle">${labels.map((s,i)=>`<text x="${185+375*i}" y="370">${s}</text>`).join('')}</g></svg>`);
  await sharp({create:{width:1120,height:400,channels:4,background:'#F6F8FA'}})
    .composite([...names.map((name,i)=>({input:path.join(root, `${name}.png`),left:10+375*i,top:35})),{input:labelSvg,left:0,top:0}])
    .png().toFile(path.join(root,'preview_contact_sheet.png'));
  for (const name of names) {
    const meta = await sharp(path.join(root, `${name}.png`)).metadata();
    const stats = await sharp(path.join(root, `${name}.png`)).stats();
    if (!meta.hasAlpha || stats.channels[3].min !== 0) throw new Error('Expected transparent background');
    console.log(`${name}: ${meta.width}x${meta.height}, transparent RGBA`);
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
