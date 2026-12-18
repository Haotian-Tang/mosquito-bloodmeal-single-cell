const path = require('node:path');
const fs = require('node:fs/promises');
const sharp = require('sharp');
const root = __dirname;
const names = ['large_cup_three_feeding','pool_7_females'];
(async () => {
  for (const name of names) {
    for (const [width,suffix] of [[700,''],[1400,'_2x']]) {
      const file=path.join(root,`${name}${suffix}.png`);
      await sharp(path.join(root,`${name}.svg`)).resize({width}).png().toFile(file);
      const meta=await sharp(file).metadata();
      const stats=await sharp(file).stats();
      if (!meta.hasAlpha || stats.channels[3].min!==0) throw new Error('Missing transparency');
      console.log(`${name}${suffix}: ${meta.width}x${meta.height}, transparent RGBA`);
    }
    await sharp(path.join(root,`${name}.png`)).flatten({background:'#FFFFFF'}).png().toFile(path.join(root,`preview_${name}_white.png`));
  }
  const feeder=await sharp(path.join(root,'large_cup_three_feeding.svg')).resize({width:245,height:210}).png().toBuffer();
  const pool=await sharp(path.join(root,'pool_7_females.svg')).resize({width:170,height:105}).png().toBuffer();
  await sharp({create:{width:485,height:260,channels:4,background:'#FFFFFF'}})
    .composite([{input:feeder,left:15,top:20},{input:pool,left:295,top:65}]).png().toFile(path.join(root,'preview_actual_sizes_white.png'));
  const svg=await fs.readFile(path.join(root,'pool_7_females.svg'),'utf8');
  if ((svg.match(/<use id="female-/g)||[]).length!==7) throw new Error('Expected exactly 7 mosquitoes');
  console.log('Exactly seven sampling profiles confirmed.');
})().catch(e=>{console.error(e);process.exitCode=1;});
